function [rho, A, B] = cca_from_scatter(S, p, K)
%CCA_FROM_SCATTER  Canonical pairs of a joint scatter matrix S = [Sxx Sxy; Syx Syy].
%   A (p x K): X-directions, B (q x K): Y-directions, normalised a'Sxx a = 1, b'Syy b = 1.
S = (S + S') / 2;
Sxx = S(1:p, 1:p);  Syy = S(p+1:end, p+1:end);  Sxy = S(1:p, p+1:end);
Wx = msqrtinv(Sxx);  Wy = msqrtinv(Syy);
[U, D, V] = svd(Wx * Sxy * Wy);
K = min([K, size(U, 2), size(V, 2)]);
A = Wx * U(:, 1:K);  B = Wy * V(:, 1:K);  d = diag(D);  rho = d(1:K);
end
function W = msqrtinv(S)
[V, E] = eig((S + S') / 2);  e = max(diag(E), 1e-12);
W = V * diag(1 ./ sqrt(e)) * V';
end
