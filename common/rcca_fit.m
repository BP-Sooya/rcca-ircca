function R = rcca_fit(Z, p, alpha, u0, S0, K, opts)
%RCCA_FIT  RCCA (alpha-divergence weighted scatter), as in the SIMODS paper (Algorithm RCCA).
%   Z = [X Y] (n x (p+q)); p = dim of X; alpha in (0,1); (u0, S0) start (S-estimate);
%   K = number of canonical pairs.  Fixed point:
%     w_i = exp(-(1-alpha)/2 * (z_i-u)' S^{-1} (z_i-u)),  u = sum w z / sum w,
%     S = sum w (z-u)(z-u)' / sum w,
%   stopped when (||w-w_old|| + ||u-u_old|| + ||S-S_old||_F)/3 <= tol (tol = 1e-3).
%   Returns R.mu, R.S (fixed point, = alpha*Sigma at the Gaussian), R.Scorr = S/alpha,
%   R.A (p x K, X-directions), R.B (q x K, Y-directions), R.rho, R.iters, R.w, R.ok.
if nargin < 7, opts = struct; end
if ~isfield(opts, 'tol'), opts.tol = 1e-3; end
if ~isfield(opts, 'maxit'), opts.maxit = 100; end
[n, m] = size(Z);
u = u0(:)';  S = S0;  w = ones(n, 1);  R.ok = false;
for it = 1:opts.maxit
    w_old = w;  u_old = u;  S_old = S;
    Zc = Z - u_old;
    d2 = sum((Zc / S_old) .* Zc, 2);
    w = exp(-(1 - alpha) / 2 * d2);
    u = (w' * Z) / sum(w);
    Zc = Z - u;
    S = (Zc .* w)' * Zc / sum(w);  S = (S + S') / 2;
    if det(S) < 1e-17, S = S + 1e-5 * eye(m); end
    err = (norm(w - w_old) + norm(u - u_old) + norm(S - S_old, 'fro')) / 3;
    if err <= opts.tol, R.ok = true; break; end
end
R.mu = u;  R.S = S;  R.Scorr = S / alpha;  R.iters = it;  R.w = w / sum(w);
[R.rho, R.A, R.B] = cca_from_scatter(S, p, K);
end
