function res = if_check(mode, varargin)
%IF_CHECK  Numerical check of the RCCA influence function, section SM6 (sm:if-check) of the supplement.
%   Gaussian model with d_x = d_y = p, Sigma_xx = Sigma_yy = I, Sigma_xy = diag(0.9, 0.6, 0.3, 0, ..., 0).
%   Theory (Proposition 4.6), with m = 2p, c = (1-alpha)/alpha and delta^2 = d0' Sigma^{-1} d0:
%     IF_RCCA(d0; rho_1) = lambda(d0) IF_CCA(d0; rho_1),  lambda = alpha^{-(m/2+2)} exp(-c delta^2 / 2),
%     IF_CCA(d0; rho_1)  = u v - rho_1 (u^2 + v^2) / 2,  u = x_1, v = y_1,
%     ASV ratio RCCA / CCA = ESS(alpha)^{-(1+4/m)},  ESS = (1+2c)^{m/2} / (1+c)^m.
%
%   res = if_check('sc', alpha, n, outfile)
%       Sensitivity curves (n+1){rho_1(Z u {d0}) - rho_1(Z)} of RCCA (exact fixed point) and classical CCA,
%       p = 5, one sample of size n (default 200000), alpha default 0.9, along the rays
%       x_1 = t, y_1 = -t;  x_1 = y_1 = t;  x_1 = t, y_1 = 0  (other coordinates zero).
%   res = if_check('var', p, n, R, alpha, outfile)
%       Monte Carlo ratios RCCA / CCA of the variances of rho_hat_k and of the mean squared angles between
%       a_hat_k and e_k, k = 1, 2, 3, over R samples of size n, with bootstrap standard errors (500 resamples).
%       alpha = [] uses the ESS 90% rule (alpha_ess).
%   Results are saved to outfile (.mat) when it is given.  MATLAB or Octave, no toolbox needed.
here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..', 'common'));
switch mode
    case 'sc'
        alpha = arg(varargin, 1, 0.9);  n = arg(varargin, 2, 200000);  outfile = arg(varargin, 3, '');
        p = 5;  m = 2 * p;  rho = [0.9 0.6 0.3 0 0];  S = design(p, rho);  c = (1 - alpha) / alpha;
        rng(1);  Z = randn(n, m) * chol(S);
        [u0, S0] = fixed_point(Z, alpha, mean(Z, 1), cov(Z, 1), 1e-13);
        r0 = cca_from_scatter(S0, p, 1);  rc0 = cca_from_scatter(cov(Z, 1), p, 1);
        rays = {'x1=t, y1=-t', 'x1=y1=t', 'x1=t, y1=0'};  dir = [1 -1; 1 1; 1 0];
        T = [0.5 1 2 3 4 5 6 8 10 12 15 20];
        res = struct('alpha', alpha, 'n', n, 'T', T, 'rays', {rays}, 'SC_RCCA', [], 'IF_RCCA', [], ...
                     'SC_CCA', [], 'IF_CCA', [], 'delta2', []);
        for j = 1:3
            for i = 1:numel(T)
                d0 = zeros(1, m);  d0(1) = dir(j, 1) * T(i);  d0(p + 1) = dir(j, 2) * T(i);
                Zp = [Z; d0];
                [~, S1] = fixed_point(Zp, alpha, u0, S0, 1e-13);
                r1 = cca_from_scatter(S1, p, 1);  rc1 = cca_from_scatter(cov(Zp, 1), p, 1);
                z2 = d0 / S * d0';  uu = d0(1);  vv = d0(p + 1);
                ifc = uu * vv - rho(1) * (uu^2 + vv^2) / 2;
                lam = alpha^(-(m / 2 + 2)) * exp(-c * z2 / 2);
                res.SC_RCCA(j, i) = (n + 1) * (r1(1) - r0(1));  res.IF_RCCA(j, i) = lam * ifc;
                res.SC_CCA(j, i) = (n + 1) * (rc1(1) - rc0(1));  res.IF_CCA(j, i) = ifc;  res.delta2(j, i) = z2;
                fprintf('%-12s t=%5.1f d2=%7.1f  SC_RCCA=%9.4f IF_RCCA=%9.4f   SC_CCA=%10.3f IF_CCA=%10.3f\n', ...
                        rays{j}, T(i), z2, res.SC_RCCA(j, i), res.IF_RCCA(j, i), res.SC_CCA(j, i), ifc);
            end
        end
        k = res.T <= 12;
        res.maxdiff_RCCA_t12 = max(max(abs(res.SC_RCCA(:, k) - res.IF_RCCA(:, k))));
        res.maxdiff_RCCA = max(abs(res.SC_RCCA(:) - res.IF_RCCA(:)));
        fprintf('max |SC - IF| for RCCA: %.4f (t <= 12), %.4f (all t)\n', res.maxdiff_RCCA_t12, res.maxdiff_RCCA);
    case 'var'
        p = arg(varargin, 1, 5);  n = arg(varargin, 2, 2000);  R = arg(varargin, 3, 5000);
        alpha = arg(varargin, 4, []);  outfile = arg(varargin, 5, '');
        m = 2 * p;  if isempty(alpha), alpha = alpha_ess(m, 0.90); end
        rho = [0.9 0.6 0.3 zeros(1, p - 3)];  S = design(p, rho);  c = (1 - alpha) / alpha;
        ess = (1 + 2 * c)^(m / 2) / (1 + c)^m;  th = ess^(-(1 + 4 / m));
        L = chol(S);  rng(7);
        RC = zeros(R, 3);  RR = RC;  AC = RC;  AR = RC;
        for r = 1:R
            Z = randn(n, m) * L;
            [rc, Ac] = cca_from_scatter(cov(Z, 1), p, 3);
            [~, V] = fixed_point(Z, alpha, mean(Z, 1), cov(Z, 1), 1e-10);
            [rr, Ar] = cca_from_scatter(V, p, 3);
            RC(r, :) = rc';  RR(r, :) = rr';  AC(r, :) = ang(Ac);  AR(r, :) = ang(Ar);
        end
        vr = var(RR, 1) ./ var(RC, 1);  ar = mean(AR.^2) ./ mean(AC.^2);
        rng(3);  B = 500;  bv = zeros(B, 3);  ba = bv;
        for b = 1:B
            ix = randi(R, R, 1);
            bv(b, :) = var(RR(ix, :), 1) ./ var(RC(ix, :), 1);  ba(b, :) = mean(AR(ix, :).^2) ./ mean(AC(ix, :).^2);
        end
        res = struct('p', p, 'm', m, 'n', n, 'R', R, 'alpha', alpha, 'ESS', ess, 'theory', th, ...
                     'var_ratio_rho', vr, 'se_var_ratio_rho', std(bv, 1), 'msq_angle_ratio', ar, ...
                     'se_msq_angle_ratio', std(ba, 1), 'n_var_rho_CCA', n * var(RC, 1), ...
                     'theory_n_var_rho_CCA', (1 - rho(1:3).^2).^2);
        fprintf('m=%d alpha=%.4f ESS=%.4f theory=%.4f\n', m, alpha, ess, th);
        fprintf('  var ratio rho_k    : %s  (se %s)\n', sprintf('%.3f ', vr), sprintf('%.3f ', res.se_var_ratio_rho));
        fprintf('  msq angle ratio a_k: %s  (se %s)\n', sprintf('%.3f ', ar), sprintf('%.3f ', res.se_msq_angle_ratio));
        fprintf('  n var(rho_CCA)     : %s  (theory %s)\n', sprintf('%.3f ', res.n_var_rho_CCA), ...
                sprintf('%.3f ', res.theory_n_var_rho_CCA));
    otherwise
        error('if_check: mode must be ''sc'' or ''var''');
end
if ~isempty(outfile), save(outfile, 'res'); end
end

function S = design(p, rho)
S = eye(2 * p);  S(1:p, p+1:end) = diag(rho);  S(p+1:end, 1:p) = diag(rho);
end

function th = ang(A)          % angle (degrees) between a_hat_k and e_k, k = 1, 2, 3
An = A(:, 1:3) ./ sqrt(sum(A(:, 1:3).^2, 1));
th = acosd(min(abs(diag(An(1:3, 1:3)))', 1));
end

function [u, S] = fixed_point(Z, alpha, u, S, tol)
%FIXED_POINT  RCCA fixed point iterated until the location and scatter change by less than tol (max norm).
for it = 1:5000
    Zc = Z - u;  d2 = sum((Zc / S) .* Zc, 2);
    w = exp(-(1 - alpha) / 2 * d2);  u1 = (w' * Z) / sum(w);
    Zc = Z - u1;  S1 = (Zc .* w)' * Zc / sum(w);  S1 = (S1 + S1') / 2;
    if max(abs(S1(:) - S(:))) < tol && max(abs(u1 - u)) < tol, u = u1;  S = S1;  return; end
    u = u1;  S = S1;
end
error('if_check: fixed point did not converge');
end

function v = arg(c, i, d)
if numel(c) >= i && ~isempty(c{i}), v = c{i}; else, v = d; end
end
