function [mu, A, B] = irmad_fit(Z, p, K)   % iteratively reweighted MAD (Nielsen 2007), 30 iterations
n = size(Z, 1);  w = ones(n, 1);
for it = 1:30
    mu = (w' * Z) / sum(w);  Zc = Z - mu;  S = (Zc .* w)' * Zc / sum(w);
    [r, A, B] = cca_from_scatter(S, p, K);
    M = Zc(:, 1:p) * A - Zc(:, p+1:end) * B;
    w = 1 - chi2cdf(sum(M.^2 ./ (2 * (1 - min(r', 1 - 1e-9))), 2), K);
end
end

