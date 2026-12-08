function [a, lam] = solve_eq_trs(Q, c, B)
%SOLVE_EQ_TRS  Global minimiser of 0.5*a'*Q*a - c'*a  s.t.  a'*B*a = 1.
%   Lemma (exact constrained block update). Q, B symmetric positive definite.
%   With u = B^{1/2} a, A = B^{-1/2} Q B^{-1/2}, g = B^{-1/2} c and lambda_1 = lambda_min(A):
%   * easy case (P1 g ~= 0, P1 = projector onto the lambda_1 eigenspace): u = (A - lam I)^{-1} g with
%     lam < lambda_1 the unique root of ||u|| = 1;
%   * hard case (P1 g = 0), u0 = (A - lambda_1 I)^+ g: if ||u0|| >= 1 the same secular equation has a
%     unique root lam <= lambda_1 (unique minimiser); if ||u0|| < 1 then lam = lambda_1 and
%     u = u0 + v with v in the lambda_1 eigenspace, ||v||^2 = 1 - ||u0||^2 (one of the minimisers).
[U, D] = eig((B + B')/2);  Bmh = U * diag(diag(D).^(-1/2)) * U';
A = Bmh * Q * Bmh;  A = (A + A')/2;  g = Bmh * c;
[V, E] = eig(A);  [ev, idx] = sort(diag(E));  V = V(:, idx);
d = V' * g;  lmin = ev(1);  scale = max(1, max(abs(ev)));
gap = ev - lmin;  up = gap > 1e-12 * scale;           % eigenvalues above lambda_1
hard = norm(d(~up)) <= 1e-10 * max(1, norm(d));       % P1 g = 0
if hard
    d(~up) = 0;  use = up;
    u0 = zeros(size(d));  u0(up) = d(up) ./ gap(up);
    solve_secular = norm(u0) >= 1;
else
    use = true(size(d));  solve_secular = true;
end
if solve_secular
    unorm = @(l) sqrt(sum(d(use).^2 ./ (ev(use) - l).^2));
    lo = lmin - norm(d) - 1;  hi = lmin;                % unorm(lo) < 1 <= unorm(hi-)
    for it = 1:300
        mid = (lo + hi)/2;
        if unorm(mid) > 1, hi = mid; else, lo = mid; end
        if hi - lo < 1e-12 * scale, break; end
    end
    lam = (lo + hi)/2;  w = zeros(size(d));  w(use) = d(use) ./ (ev(use) - lam);
else
    lam = lmin;  w = u0;  j = find(~up, 1);  w(j) = sqrt(1 - norm(u0)^2);
end
u = V * w;  u = u / norm(u);
a = Bmh * u;
end
