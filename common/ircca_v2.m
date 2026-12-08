function [A, Bm, rho, info] = ircca_v2(X, Y, Bx, By, tau, A0, B0, opts)
%IRCCA_V2  Sequential IRCCA (SIMODS version).
%   X (n x p), Y (n x q): centred data.  Bx, By: ANY robust scatter estimates of
%   Sigma_xx and Sigma_yy (FMCD, RCCA blocks, ...).  tau = 1 - alpha in (0,1).
%   A0 (p x K), B0 (q x K): initial pairs (e.g. the RCCA canonical vectors).
%   Main features:
%     * sigma_k = 1.4826*MAD of the INITIAL residuals, fixed during the iterations;
%     * deflation by Sigma-orthogonality constraints (default); [superseded] rho~_{kl} = mean( l''_tau(v0/sigma_k) .* (X*a_l) .* (Y*b_l) )
%       instead of the reported correlation, and penalty b'*M_k*a / sigma_k^2;
%     * each block update solved exactly on the constraint (solve_eq_trs);
%     * reported correlation: Gnanadesikan-Kettenring with the MAD (gk_corr).
%   opts.deflation = 'orthogonal' (default since 2026-11-21: a'*Bx*a_l = 0, b'*By*b_l = 0, l<k),
%                    'curvature' or 'reported' (earlier penalty rules, not used in the paper).
%   The penalty versions collapse onto the first pair when rho_1 is close to 1 (images).
if nargin < 8, opts = struct; end
if ~isfield(opts, 'deflation'), opts.deflation = 'orthogonal'; end
if ~isfield(opts, 'maxit'), opts.maxit = 500; end
if ~isfield(opts, 'tol'), opts.tol = 1e-10; end
[~, p] = size(X);  q = size(Y, 2);  K = size(A0, 2);
A = zeros(p, K);  Bm = zeros(q, K);  rho = zeros(K, 1);
info.sigma = zeros(K, 1);  info.niter = zeros(K, 1);  info.obj = cell(K, 1);
l2 = @(v) (1 - tau * v.^2) .* exp(-0.5 * tau * v.^2);       % l''_tau
for k = 1:K
    a0 = A0(:, k);  b0 = B0(:, k);
    if strcmp(opts.deflation, 'orthogonal') && k > 1
        Ap = A(:, 1:k-1);  Bp = Bm(:, 1:k-1);
        a0 = a0 - Ap * ((Ap' * Bx * Ap) \ (Ap' * Bx * a0));    % Bx-orthogonal projection
        b0 = b0 - Bp * ((Bp' * By * Bp) \ (Bp' * By * b0));
    end
    a0 = a0 / sqrt(a0' * Bx * a0);
    b0 = b0 / sqrt(b0' * By * b0);
    v0 = X * a0 - Y * b0;
    sig = 1.4826 * mad(v0, 1);
    if strcmp(opts.deflation, 'orthogonal')
        if k > 1
            Nx = null((Bx * Ap)');  Ny = null((By * Bp)');
        else
            Nx = eye(p);  Ny = eye(q);
        end
        u0 = Nx \ a0;  w0 = Ny \ b0;
        [u, w, hist] = ircca_pair(X * Nx, Y * Ny, Nx' * Bx * Nx, Ny' * By * Ny, ...
            zeros(size(Ny, 2), size(Nx, 2)), tau, u0, w0, sig, opts);
        a = Nx * u;  b = Ny * w;
    else
        M = zeros(q, p);
        for l = 1:k-1
            if strcmp(opts.deflation, 'curvature')
                coef = mean(l2(v0 / sig) .* (X * A(:, l)) .* (Y * Bm(:, l)));
            else
                coef = rho(l);
            end
            M = M + coef * (By * Bm(:, l)) * (A(:, l)' * Bx);
        end
        [a, b, hist] = ircca_pair(X, Y, Bx, By, M, tau, a0, b0, sig, opts);
    end
    A(:, k) = a;  Bm(:, k) = b;  rho(k) = gk_corr(X * a, Y * b);
    info.sigma(k) = sig;  info.niter(k) = numel(hist) - 1;  info.obj{k} = hist;
end
end

function [a, b, hist] = ircca_pair(X, Y, Bx, By, M, tau, a, b, sig, opts)
n = size(X, 1);
obj = @(a, b) mean((1 - exp(-0.5 * tau * ((X*a - Y*b)/sig).^2)) / tau) + (b' * M * a) / sig^2;
hist = obj(a, b);
for it = 1:opts.maxit
    t = Y * b;  w = exp(-0.5 * tau * ((X*a - t)/sig).^2);
    Q = (X .* w)' * X / (n * sig^2);
    c = (X .* w)' * t / (n * sig^2) - (M' * b) / sig^2;
    a = solve_eq_trs(Q, c, Bx);
    s = X * a;  w = exp(-0.5 * tau * ((s - Y*b)/sig).^2);
    Q = (Y .* w)' * Y / (n * sig^2);
    c = (Y .* w)' * s / (n * sig^2) - (M * a) / sig^2;
    b = solve_eq_trs(Q, c, By);
    hist(end+1) = obj(a, b); %#ok<AGROW>
    if abs(hist(end-1) - hist(end)) <= opts.tol * max(1, abs(hist(end))), break; end
end
end
