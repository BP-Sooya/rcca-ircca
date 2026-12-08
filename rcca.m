function [A, B, rho, out] = rcca(X, Y, K, opts)
%RCCA  Robust CCA from the alpha-divergence weighted scatter matrix (Section 3.1, Algorithm SM2.1 of the supplement).
%
%   [A, B, rho] = rcca(X, Y, K)
%   [A, B, rho, out] = rcca(X, Y, K, opts)
%
%   X (n x p), Y (n x q): paired observations (rows).  K: number of canonical pairs.
%   A (p x K), B (q x K): canonical directions, normalised by the corrected scatter,
%   a_k' * Sxx * a_k = 1 and b_k' * Syy * b_k = 1 with [Sxx Sxy; Syx Syy] = out.Sigma.
%   rho (K x 1): canonical correlations.
%
%   The estimator is the fixed point of
%       w_i = exp{-(1-alpha)/2 (d_i - u)' S^{-1} (d_i - u)},   d_i = [x_i' y_i']',
%       u = sum_i w_i d_i / sum_i w_i,   S = sum_i w_i (d_i - u)(d_i - u)' / sum_i w_i,
%   started from a high-breakdown estimate.  At the Gaussian model the fixed point is
%   (u, alpha*Sigma) (Theorem 4.2), so out.Sigma = S/alpha is the corrected scatter; the canonical
%   correlations and directions do not depend on this correction.
%
%   opts (all optional):
%     .alpha   robustness parameter in (0,1); default: Gaussian ESS rule with target 0.90
%              (alpha_ess(p+q, 0.90), Section 5.1)
%     .start   'S' (default; Rocke S-estimator from R package rrcov, needs Rscript on the PATH),
%              'FMCD' (reweighted FAST-MCD, MATLAB robustcov) or 'given' (use .mu0 and .S0)
%     .mu0, .S0  starting location (1 x (p+q)) and scatter ((p+q) x (p+q)) for start = 'given'
%     .nsub    the start is computed on a random subsample of this size (default 20000)
%     .tol, .maxit  stopping rule of the fixed point (defaults 1e-3 and 100)
%     .seed    seed of the subsample (default 828803)
%   If the S-estimator fails (rrcov's Rocke S fails for p+q >= 100), FMCD is used instead.
%
%   out: .mu (location), .Sigma (corrected scatter), .S (fixed point), .w (normalised weights,
%        small for outliers), .alpha, .iters, .converged, .start (start actually used).
%
%   Example: see demo_rcca_ircca.m.   See also IRCCA, ALPHA_ESS.
here = fileparts(mfilename('fullpath'));  if exist(fullfile(here, 'common'), 'dir'), addpath(fullfile(here, 'common')); end
if nargin < 4, opts = struct; end
[n, p] = size(X);  q = size(Y, 2);  Z = [X Y];
if ~isfield(opts, 'alpha'), opts.alpha = alpha_ess(p + q, 0.90); end
if ~isfield(opts, 'start'), opts.start = 'S'; end
if ~isfield(opts, 'nsub'),  opts.nsub = 20000; end
if ~isfield(opts, 'seed'),  opts.seed = 828803; end
fo = struct;  if isfield(opts, 'tol'), fo.tol = opts.tol; end;  if isfield(opts, 'maxit'), fo.maxit = opts.maxit; end
rs = RandStream('mt19937ar', 'Seed', opts.seed);
Zs = Z(randperm(rs, n, min(n, opts.nsub)), :);
start = upper(opts.start);
switch start
    case 'GIVEN'
        mu0 = opts.mu0;  S0 = opts.S0;
    case 'S'
        o = r_fit(Zs, p, K, {'S'});  mu0 = o.S.mu;  S0 = o.S.Sigma;
        if ~all(isfinite(S0(:)))
            warning('rcca:Sfailed', 'S-estimator failed; starting from FMCD.');
            start = 'FMCD';  [mu0, S0] = fmcd_scatter(Zs, opts.seed);
        end
    case 'FMCD'
        [mu0, S0] = fmcd_scatter(Zs, opts.seed);
    otherwise
        error('rcca:start', 'opts.start must be ''S'', ''FMCD'' or ''given''.');
end
R = rcca_fit(Z, p, opts.alpha, mu0, S0, K, fo);
if ~R.ok, warning('rcca:maxit', 'fixed point not converged in %d iterations.', R.iters); end
[rho, A, B] = cca_from_scatter(R.Scorr, p, K);
out = struct('mu', R.mu, 'Sigma', R.Scorr, 'S', R.S, 'w', R.w, 'alpha', opts.alpha, ...
             'iters', R.iters, 'converged', R.ok, 'start', start);
end
