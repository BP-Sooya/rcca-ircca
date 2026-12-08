function [A, B, rho] = rar_lts(X, Y, K, h, maxit, tol, seed, nstart)
%RAR_LTS  Robust alternating regression CCA with LTS regressions (Branco et al. 2005; non-sparse
%   version of Wilms & Croux 2016).
%   The elemental and C-step fits use the minimum-norm least-squares solution (pinv), because after
%   deflation the design is rank deficient.
if nargin < 4, h = 0.75; end
if nargin < 5, maxit = 50; end
if nargin < 6, tol = 1e-4; end
if nargin < 7, seed = 0; end
if nargin < 8, nstart = 10; end
p = size(X, 2);  q = size(Y, 2);
A = zeros(p, K);  B = zeros(q, K);  rho = zeros(K, 1);
Tx = eye(p);  Ty = eye(q);  Xd = X;  Yd = Y;
for k = 1:K
    Cx = cov(Xd);  Cy = cov(Yd);
    Cxy = (Xd - mean(Xd))' * (Yd - mean(Yd)) / (size(Xd, 1) - 1);
    Wx = pinv(psqrt(Cx));  Wy = pinv(psqrt(Cy));
    [~, ~, V] = svd(Wx * Cxy * Wy);  b = Wy * V(:, 1);
    wa = [];  wb = [];
    for it = 1:maxit
        if it == 1, ns = nstart; else, ns = 3; end
        u = Yd * b;  [a, ~, wa] = lts(Xd, u, h, ns, seed + it, wa);  a = a / rscale(Xd * a);
        s = Xd * a;  [bn, ~, wb] = lts(Yd, s, h, ns, seed + it, wb);  bn = bn / rscale(Yd * bn);
        if norm(bn - b) < tol * norm(b), b = bn; break; end
        b = bn;
    end
    s = Xd * a;  t = Yd * b;
    A(:, k) = Tx * a;  B(:, k) = Ty * b;
    ss = s / rscale(s);  tt = t / rscale(t);
    sp = rscale(ss + tt)^2;  sm = rscale(ss - tt)^2;  rho(k) = (sp - sm) / (sp + sm);
    cx = zeros(p, 1);  cy = zeros(q, 1);
    for j = 1:p, c = lts(s, Xd(:, j), h, 3, seed, []); cx(j) = c(1); end
    for j = 1:q, c = lts(t, Yd(:, j), h, 3, seed, []); cy(j) = c(1); end
    cx = rowspace(Xd, cx);  cy = rowspace(Yd, cy);
    cx = cx / (cx' * a);  cy = cy / (cy' * b);
    Px = eye(p) - a * cx';  Py = eye(q) - b * cy';
    Tx = Tx * Px;  Ty = Ty * Py;  Xd = Xd * Px;  Yd = Yd * Py;
end
end

function [slope, icpt, best] = lts(X, y, h, nstart, seed, beta0)
[n, p] = size(X);  hh = ceil(h * n);  Xi = [ones(n, 1) X];
rs = RandStream('mt19937ar', 'Seed', seed);  best = [];  bobj = inf;
for s = 1:nstart
    if ~isempty(beta0) && s == 1
        beta = beta0;
    else
        idx = randperm(rs, n, min(n, p + 1 + 5));
        beta = pinv(Xi(idx, :)) * y(idx);
    end
    for c = 1:20
        r2 = (y - Xi * beta).^2;  [~, o] = sort(r2);  keep = o(1:hh);
        nb = pinv(Xi(keep, :)) * y(keep);
        if max(abs(nb - beta)) < 1e-10, break; end
        beta = nb;
    end
    r2 = sort((y - Xi * beta).^2);  obj = sum(r2(1:hh));
    if obj < bobj, best = beta; bobj = obj; end
end
slope = best(2:end);  icpt = best(1);
end

function s = rscale(v)
s = 1.4826 * median(abs(v - median(v)));
end

function c = rowspace(M, c)
[~, S, V] = svd(M - mean(M), 'econ');  sv = diag(S);  r = sum(sv > 1e-8 * sv(1));
V = V(:, 1:r);  c = V * (V' * c);
end

function R = psqrt(S)
[V, E] = eig((S + S') / 2);  e = diag(E);  e(e <= 1e-10 * max(e)) = 0;
R = V * diag(sqrt(e)) * V';
end
