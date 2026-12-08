%DEMO_RCCA_IRCCA  Minimal example of RCCA and IRCCA (design of Section 6.1, point-mass contamination).
%   Run from this folder.  Needs the Statistics and Machine Learning Toolbox; the default S start of
%   RCCA needs R with the package rrcov (Rscript on the PATH).  Without R, set start = 'FMCD' below.
here = fileparts(mfilename('fullpath'));  addpath(here, fullfile(here, 'common'));
start = 'S';                                  % or 'FMCD' if R is not installed
rng(1);  n = 2000;  p = 10;  q = 10;  K = 5;  h = 0.10;
psi = [0.9 0.8 0.7 0.6 0.5 zeros(1, p - 5)];
zx = randn(n, p);  zy = zx .* psi + randn(n, q) .* sqrt(1 - psi.^2);
X = zx + sqrt(0.75) * randn(n, p);  Y = zy + sqrt(0.75) * randn(n, q);
bad = randperm(n, round(h * n));                               % 10% point mass in both views
X(bad, :) = 6.5 + sqrt(0.07) * randn(numel(bad), p);
Y(bad, :) = 6.5 + sqrt(0.07) * randn(numel(bad), q);
E = eye(p);  E = E(:, 1:K);                                    % true X-directions (up to scale)
unitc = @(A) A ./ sqrt(sum(A.^2, 1));  ang = @(A) acosd(min(1, abs(sum(unitc(A) .* E, 1))));

[~, Ac] = canoncorr(X, Y);                                     % classical CCA
good = setdiff(1:n, bad);  [~, Ao] = canoncorr(X(good, :), Y(good, :));   % oracle: CCA on clean rows
[Ar, Br, rr, o] = rcca(X, Y, K, struct('start', start));       % RCCA
[Ai, Bi, ri]    = ircca(X, Y, K, struct('rcca', struct('start', start)));   % IRCCA (RCCA start)

fprintf('alpha = %.4f (ESS rule), start = %s, %d fixed-point iterations\n', o.alpha, o.start, o.iters);
fprintf('angle (deg) between a_k and e_k, k = 1..%d\n', K);
fprintf('  CCA   %s\n', sprintf('%6.1f', ang(Ac(:, 1:K))));
fprintf('  oracle%s\n', sprintf('%6.1f', ang(Ao(:, 1:K))));
fprintf('  RCCA  %s\n', sprintf('%6.1f', ang(Ar)));
fprintf('  IRCCA %s\n', sprintf('%6.1f', ang(Ai)));
fprintf('true rho          %s\n', sprintf('%6.3f', psi(1:K) / 1.75));
fprintf('RCCA rho          %s\n', sprintf('%6.3f', rr));
fprintf('IRCCA rho (GK)    %s\n', sprintf('%6.3f', ri));
fprintf('mean RCCA weight: outliers %.2g, clean %.2g\n', mean(o.w(bad)) * n, mean(o.w(setdiff(1:n, bad))) * n);
