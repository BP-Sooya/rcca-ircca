function cd_sub20k(name, datadir, outdir, opts)
%CD_SUB20K  Change detection, original image: RCCA and IRCCA fitted on the same 20000 pixels as the
%   robust competitors (FMCD, S, MM, RAR-LTS, ccaPP), compared with the paper's protocol, where RCCA and
%   IRCCA use all pixels or 300000 random pixels (cd_run).  Same pixels (cd_pixels with the index
%   files), same S start (Rocke S from rrcov on the 20000 pixels, seeded in r/fit_R.R), same alpha, tau
%   and scoring as cd_run.  Saves for each scene:
%     methods = {'RCCA-full','IRCCA-full','RCCA-20k','IRCCA-20k'},
%     AUC, KAP (Cohen's kappa at the chi2_K(0.99) threshold) on all labelled pixels of the image,
%     TIME = [S start, RCCA full, IRCCA full, RCCA 20k, IRCCA 20k] in seconds (S inside R),
%     nfit = number of pixels used by the full fit.
%   Example: cd_sub20k('Nanjing', '../data', 'results/change_detection_sub20k')
if nargin < 4, opts = struct; end
here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..', 'common'));
if ~isfield(opts, 'idxdir'), opts.idxdir = fullfile(here, 'cd_subsample_idx'); end
fn = fullfile(outdir, sprintf('cd_sub20k_%s.mat', name));
if exist(fn, 'file'), return; end
if ~exist(outdir, 'dir'), mkdir(outdir); end
[IX, IY, CH, LAB] = load_scene(name, datadir);
[H, W, p] = size(IX);  q = size(IY, 3);  K = min(p, q);  n = H * W;
X = double(reshape(IX, [], p));  Y = double(reshape(IY, [], q));  ch = CH(:);  lab = LAB(:);  Z = [X Y];
[fit, sub] = cd_pixels(name, n, 0, opts.idxdir);
Zf = Z(fit, :);  Zs = Z(sub, :);  nfit = numel(fit);
alpha = alpha_ess(p + q, 0.90);  tau = 0.22;
TIME = nan(1, 5);
o = r_fit(Zs, p, K, {'S'});  TIME(1) = o.S.time;
mu0 = o.S.mu;  S0 = o.S.Sigma;
if ~all(isfinite(S0(:)))                       % Rocke S failed: FMCD start, as in cd_fit_all
    [mu0, S0] = fmcd_scatter(Zs, 1);
end
methods = {'RCCA-full', 'IRCCA-full', 'RCCA-20k', 'IRCCA-20k'};
est = cell(1, 4);  data = {Zf, Zs};
for r = 1:2
    Zr = data{r};
    t0 = tic;  Rc = rcca_fit(Zr, p, alpha, mu0, S0, K);  TIME(2 * r) = toc(t0);
    if ~Rc.ok, continue; end
    est{2 * r - 1} = {Rc.mu, Rc.A, Rc.B};  Sc = Rc.Scorr;
    t0 = tic;
    [Ai, Bi] = ircca_v2(Zr(:, 1:p) - Rc.mu(1:p), Zr(:, p+1:end) - Rc.mu(p+1:end), ...
                        Sc(1:p, 1:p), Sc(p+1:end, p+1:end), tau, Rc.A, Rc.B);
    TIME(2 * r + 1) = toc(t0);
    est{2 * r} = {Rc.mu, Ai, Bi};
end
AUC = nan(1, 4);  KAP = AUC;  thr = 2 * gammaincinv(0.99, K / 2);
for j = 1:4
    if isempty(est{j}), continue; end
    [mu, A, Bv] = est{j}{:};
    M = (X - mu(1:p)) * A(:, 1:K) - (Y - mu(p+1:end)) * Bv(:, 1:K);
    T = sum((M ./ (1.4826 * mad(M, 1))).^2, 2);
    AUC(j) = auc_score(T(lab), ch(lab));
    pred = T(lab) > thr;  tr = ch(lab);
    po = mean(pred == tr);  pe = mean(pred) * mean(tr) + mean(~pred) * mean(~tr);  KAP(j) = (po - pe) / (1 - pe);
end
fprintf('%s (n=%d, fit=%d): AUC %s  time %s\n', name, n, nfit, sprintf('%.3f ', AUC), sprintf('%.1f ', TIME));
save(fn, 'name', 'methods', 'AUC', 'KAP', 'TIME', 'est', 'alpha', 'tau', 'p', 'q', 'K', 'n', 'nfit', '-v7');
end
