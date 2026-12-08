function res = mismatch_sim(R, outfile)
%MISMATCH_SIM  Random versus systematic mismatched pairs, section SM11 (sm:mismatch) of the supplement.
%   Gaussian, d_x = d_y = 5, Sigma_xx = Sigma_yy = I, Sigma_xy = diag(0.9, 0.6, 0.3, 0, 0).  A fraction eps of
%   the y_i is replaced by an independent N(0, I) draw (random mismatch).  In the systematic case the replaced
%   y_i also has y_i5 = 0.9 x_i5 + sqrt(0.19) e_i, which keeps the marginal of y and adds 0.9 eps e_5 e_5' to
%   Sigma_xy, so the third canonical pair switches to e_5 for eps > 0.25.
%   Classical CCA, n in {500, 5000}, eps in {0, 0.1, ..., 0.4}, R replicates (default 200).  Reports the mean
%   angles (degrees) of a_hat_k and b_hat_k to e_k, k = 1, 2, 3, and the mean of rho_hat_k / {(1-eps) rho_k}.
%   The generator is reset for every (n, type, eps), so all cells share the clean data.
if nargin < 1 || isempty(R), R = 200; end
if nargin < 2, outfile = ''; end
here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..', 'common'));
p = 5;  q = 5;  K = 3;  rho = [0.9 0.6 0.3 0 0];  E = eye(p);  E = E(:, 1:K);
N = [500 5000];  types = {'random', 'systematic'};  EPS = 0:0.1:0.4;
res = struct('n', {}, 'type', {}, 'eps', {}, 'angle_a', {}, 'angle_b', {}, 'rho_ratio', {});
for n = N
    for t = 1:2
        for eps = EPS
            rng(2026);  aa = zeros(R, K);  ab = aa;  rr = aa;
            for r = 1:R
                Lt = randn(n, p);
                X = sqrt(rho) .* Lt + sqrt(1 - rho) .* randn(n, p);
                Y = sqrt(rho) .* Lt + sqrt(1 - rho) .* randn(n, q);
                mm = round(eps * n);  Y(1:mm, :) = randn(mm, q);
                if t == 2 && mm > 0, Y(1:mm, 5) = 0.9 * X(1:mm, 5) + sqrt(1 - 0.81) * randn(mm, 1); end
                [rh, A, B] = cca_from_scatter(cov([X Y], 1), p, K);
                aa(r, :) = angle_deg(E, A);  ab(r, :) = angle_deg(E, B);
                rr(r, :) = rh(1:K)' ./ ((1 - eps) * rho(1:K));
            end
            res(end+1) = struct('n', n, 'type', types{t}, 'eps', eps, 'angle_a', mean(aa), ...
                                'angle_b', mean(ab), 'rho_ratio', mean(rr)); %#ok<AGROW>
            fprintf('n=%5d %-10s eps=%.1f  angle a %5.1f %5.1f %5.1f  angle b %5.1f %5.1f %5.1f  ratio %.3f %.3f %.3f\n', ...
                    n, types{t}, eps, mean(aa), mean(ab), mean(rr));
        end
    end
end
if ~isempty(outfile), save(outfile, 'res'); end
end
