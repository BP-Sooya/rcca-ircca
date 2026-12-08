function res = are_check(tau, n, R, outfile)
%ARE_CHECK  Monte Carlo check of eq. (are), section SM of the supplement.
%   Gaussian, d_x = d_y = 4, Sigma_xx = Sigma_yy = I, Sigma_xy = diag(0.9, 0.6, 0.3, 0), K = 2 pairs.
%   IRCCA with the oracle location 0 and oracle blocks I, started at the truth, against its least-squares
%   counterpart with the same blocks (Welsch loss with tau = 1e-6).  Reports the ratio of the Monte Carlo
%   covariances of the direction errors, trace of the error covariance of a_k and b_k, k = 1, 2, and 1/ARE(tau).
if nargin < 4, outfile = ''; end
here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..', 'common'));
p = 4;  K = 2;  rho = [0.9 0.6 0.3 0];  E = eye(p);  E = E(:, 1:K);  rng(11);
eI = zeros(R, 2 * p * K);  eL = eI;
for r = 1:R
    Lt = randn(n, p);
    X = sqrt(rho) .* Lt + sqrt(1 - rho) .* randn(n, p);
    Y = sqrt(rho) .* Lt + sqrt(1 - rho) .* randn(n, p);
    [A, B] = ircca_v2(X, Y, eye(p), eye(p), tau, E, E);
    [AL, BL] = ircca_v2(X, Y, eye(p), eye(p), 1e-6, E, E);
    s = sign(sum(A .* E));  A = A .* s;  B = B .* s;
    s = sign(sum(AL .* E));  AL = AL .* s;  BL = BL .* s;
    eI(r, :) = [A(:) - E(:); B(:) - E(:)]';  eL(r, :) = [AL(:) - E(:); BL(:) - E(:)]';
end
ix = @(k) [(k - 1) * p + (1:p), p * K + (k - 1) * p + (1:p)];
ratio = zeros(1, K);  se = ratio;
for k = 1:K
    tI = sum(eI(:, ix(k)).^2, 2);  tL = sum(eL(:, ix(k)).^2, 2);
    ratio(k) = mean(tI) / mean(tL);
    % delta-method standard error of a ratio of means of paired samples
    g = [1 / mean(tL), -mean(tI) / mean(tL)^2];  C = cov([tI tL]);
    se(k) = sqrt(g * C * g' / R);
end
theory = (1 + tau)^3 / (1 + 2 * tau)^1.5;
res = struct('tau', tau, 'n', n, 'R', R, 'ratio', ratio, 'se', se, 'theory', theory);
fprintf('tau=%.2f n=%d R=%d  ratio k=1 %.3f (%.3f)  k=2 %.3f (%.3f)  theory %.3f\n', tau, n, R, ratio(1), se(1), ratio(2), se(2), theory);
if ~isempty(outfile), save(outfile, 'res'); end
end
