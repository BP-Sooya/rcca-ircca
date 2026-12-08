function digits_run(eps, R, outfile, datafile)
%DIGITS_RUN  Digits with systematic mismatch (Section 6.2 of the paper), version 2 (2026-12-04): as digits_run,
%   with all competitors of the other experiments (MM, ccaPP with Spearman and M association, RAR-LTS) and
%   an oracle row, classical CCA on the same n pairs with their correct partners.  The pool split and the
%   replicate stream are those of digits_run, so replicates 1-30 use the same data as the first version.
%   Data: the 1797 8x8 handwritten digits of the UCI optical recognition data set (optdigits.tes,
%   64 pixel values and the label per row).  x = left half of the image (columns 1-4), y = right half
%   (columns 5-8), each reduced to its first 10 principal components over all 1797 images.  A random
%   two thirds of the images form the pool, and the target is the first K = 3 canonical pairs of
%   classical CCA on the whole pool.  In each of R replicates n = 1000 pairs are drawn from the pool
%   and, for a fraction eps of them, the right half of a digit c is replaced by the right half of a
%   random pool image of digit c+1 (mod 10).
%   Methods: Oracle, CCA, FMCD (reweighted, rrcov via robustcov), S (Rocke, rrcov), MM (rrcov), ccaPP-S, ccaPP-M,
%   RAR-LTS, and RCCA and IRCCA from the S start (the default) and from the FMCD start.  Scores, in the Sigma_xx metric of the pool: the angle in
%   degrees between ahat_k and the target, k = 1..K (ANG), and the largest principal angle between the
%   K-dimensional subspaces spanned by ahat_1..ahat_K and by the target (SUB).  The first two canonical
%   correlations of the pool are almost equal (rho_1 - rho_2 = 0.002 to 0.03 over random pool splits), so
%   the angles of ahat_1 and ahat_2 separately depend on the split, whereas SUB does not.
%   Example: digits_run(0.1, 100, 'results/digits_eps0.10.mat', 'digits/optdigits_tes.csv')
here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..', 'common'));
if nargin < 4, datafile = fullfile(here, 'optdigits_tes.csv'); end
if exist(outfile, 'file'), return; end
D = dlmread(datafile, ',');  lab = D(:, 65);  P = D(:, 1:64);  N = size(P, 1);
col = mod(0:63, 8);                                 % column of each pixel, row-major 8 x 8 images
X = pcs(P(:, col < 4), 10);  Y = pcs(P(:, col >= 4), 10);
n = 1000;  K = 3;  p = 10;  tau = 0.22;  alpha = alpha_ess(2 * p, 0.90);
rs = RandStream('mt19937ar', 'Seed', 1);
perm = randperm(rs, N);  pool = perm(floor(N / 3) + 1:end);
[~, Ao] = cca_from_scatter(cov([X(pool, :) Y(pool, :)], 1), p, K);  Sxx = cov(X(pool, :), 1);
ang = @(V) acosd(min(1, abs(sum(V .* (Sxx * Ao), 1)) ./ sqrt(sum(V .* (Sxx * V), 1) .* sum(Ao .* (Sxx * Ao), 1))));
M = {'CCA', 'FMCD', 'S', 'RCCA', 'IRCCA', 'RCCA-FMCD', 'IRCCA-FMCD', 'Oracle', 'MM', 'ccaPP-S', 'ccaPP-M', 'RAR-LTS'};
ANG = nan(R, K, numel(M));  SUB = nan(R, numel(M));
Rx = sqrtm(Sxx);  Qo = orth(Rx * Ao);
subang = @(V) acosd(min(1, min(svd(orth(Rx * V)' * Qo))));
rs = RandStream('mt19937ar', 'Seed', 828803 + round(1000 * eps));
ck = [outfile '.part.mat'];  r0 = 0;                % checkpoint after every replicate, so a killed run resumes
if exist(ck, 'file'), C = load(ck);  ANG = C.ANG;  SUB = C.SUB;  r0 = C.r; end
for r = 1:R
    idx = pool(randperm(rs, numel(pool), n));  Xs = X(idx, :);  Ys = Y(idx, :);
    bad = randperm(rs, n, round(eps * n));
    for i = bad
        cand = pool(lab(pool) == mod(lab(idx(i)) + 1, 10));
        Ys(i, :) = Y(cand(randi(rs, numel(cand))), :);
    end
    if r <= r0, continue; end                       % replay the random draws of finished replicates only
    Z = [Xs Ys];
    [~, A] = cca_from_scatter(cov(Z, 1), p, K);  ANG(r, :, 1) = ang(A);  SUB(r, 1) = subang(A);
    [muF, SF] = fmcd_scatter(Z, r);  [~, A] = cca_from_scatter(SF, p, K);  ANG(r, :, 2) = ang(A);  SUB(r, 2) = subang(A);
    [~, A] = cca_from_scatter(cov([Xs Y(idx, :)], 1), p, K);  ANG(r, :, 8) = ang(A);  SUB(r, 8) = subang(A);   % oracle
    o = r_fit(Z, p, K, {'S', 'MM', 'ccaS', 'ccaM'});
    for t = 1:2
        if all(isfinite(o.S.Sigma(:))), break; end
        setenv('RCCA_R_SEED', num2str(20261203 + t));  o2 = r_fit(Z, p, K, {'S'});  o.S = o2.S;
    end
    setenv('RCCA_R_SEED', '20261203');
    [~, A] = cca_from_scatter(o.S.Sigma, p, K);  ANG(r, :, 3) = ang(A);  SUB(r, 3) = subang(A);
    if all(isfinite(o.MM.Sigma(:))), [~, A] = cca_from_scatter(o.MM.Sigma, p, K);  ANG(r, :, 9) = ang(A);  SUB(r, 9) = subang(A); end
    if all(isfinite(o.ccaS.A(:))), ANG(r, :, 10) = ang(o.ccaS.A);  SUB(r, 10) = subang(o.ccaS.A); end
    if all(isfinite(o.ccaM.A(:))), ANG(r, :, 11) = ang(o.ccaM.A);  SUB(r, 11) = subang(o.ccaM.A); end
    A = rar_lts(Xs, Ys, K, 0.75, 50, 1e-4, r);  ANG(r, :, 12) = ang(A);  SUB(r, 12) = subang(A);
    starts = {{o.S.mu, o.S.Sigma}, {muF, SF}};
    for j = 1:2
        Rc = rcca_fit(Z, p, alpha, starts{j}{1}, starts{j}{2}, K);
        if ~Rc.ok, continue; end
        ANG(r, :, 2 + 2 * j) = ang(Rc.A);  SUB(r, 2 + 2 * j) = subang(Rc.A);
        Sc = Rc.Scorr;
        Ai = ircca_v2(Xs - Rc.mu(1:p), Ys - Rc.mu(p+1:end), Sc(1:p, 1:p), Sc(p+1:end, p+1:end), tau, Rc.A, Rc.B);
        ANG(r, :, 3 + 2 * j) = ang(Ai);  SUB(r, 3 + 2 * j) = subang(Ai);
    end
    save(ck, 'ANG', 'SUB', 'r', '-v7');
end
methods = M;  save(outfile, 'eps', 'R', 'methods', 'ANG', 'SUB', 'alpha', 'tau', '-v7');  delete(ck);
fprintf('eps = %.2f, R = %d: mean angle over k, and largest subspace angle\n', eps, R);
for j = 1:numel(M), fprintf('  %-11s %5.1f  %5.1f\n', M{j}, mean(mean(ANG(:, :, j), 2), 'omitnan'), mean(SUB(:, j), 'omitnan')); end
end

function S = pcs(V, k)
Vc = V - mean(V, 1);  [U, Sg] = svd(Vc, 'econ');  S = U(:, 1:k) * Sg(1:k, 1:k);
end
