function cd_run(name, datadir, outdir, opts)
%CD_RUN  Change detection on one scene, original image only: the AUC and Cohen's kappa of Tables
%   tab:cd and tab:sm-cd-kappa of the paper.  Fixed pixels and seeds:
%   canonical pairs from all pixels, or 300000 random pixels for
%   larger scenes, and the S start, FMCD, S, MM and RAR-LTS from 20000 random pixels (cd_pixels, read
%   from the index files in opts.idxdir, default cd_subsample_idx next to this file).  In addition RCCA
%   and IRCCA are rerun from the FMCD start (RCCA-FMCD, IRCCA-FMCD), to check that the start does not
%   matter (Section 5.3), and the computing time of each method is saved.
%   opts.ccapp (default false): also fit ccaPP here; otherwise cd_run_ccapp gives the ccaPP rows on
%   the same 20000 pixels.  opts.rar_maxp (default 10): RAR-LTS only for d_x <= rar_maxp.
%   Example: cd_run('Nanjing', '../data', 'results/change_detection')
if nargin < 4, opts = struct; end
if ~isfield(opts, 'ccapp'), opts.ccapp = false; end
if ~isfield(opts, 'rar_maxp'), opts.rar_maxp = 10; end
here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..', 'common'));
if ~isfield(opts, 'idxdir'), opts.idxdir = fullfile(here, 'cd_subsample_idx'); end
fn = fullfile(outdir, sprintf('cd_%s.mat', name));
if exist(fn, 'file'), return; end
if ~exist(outdir, 'dir'), mkdir(outdir); end
[IX, IY, CH, LAB] = load_scene(name, datadir);
[H, W, p] = size(IX);  q = size(IY, 3);  K = min(p, q);  n = H * W;
X = reshape(IX, [], p);  Y = reshape(IY, [], q);  ch = CH(:);  lab = LAB(:);  Z = [X Y];
[fit, sub] = cd_pixels(name, n, 0, opts.idxdir);
Zf = Z(fit, :);  Zs = Z(sub, :);
alpha = alpha_ess(p + q, 0.90);  tau = 0.22;
[est, ex] = cd_fit_all(Zf, Zs, p, K, alpha, tau, 0, opts.rar_maxp, opts.ccapp);
methods = {'CCA', 'IR-MAD', 'FMCD', 'S', 'MM', 'RAR-LTS', 'RCCA', 'IRCCA', 'ccaPP-S', 'ccaPP-M', ...
           'RCCA-FMCD', 'IRCCA-FMCD'};
est(11:12) = {[]};  TIME = [ex.time nan(1, 2)];
if ~isempty(ex.F)
    t0 = tic;  Rc = rcca_fit(Zf, p, alpha, ex.F{1}, ex.F{2}, K);  TIME(11) = toc(t0);
    if Rc.ok
        est{11} = {Rc.mu, Rc.A, Rc.B, true};  Sc = Rc.Scorr;  t0 = tic;
        [Ai, Bi] = ircca_v2(Zf(:, 1:p) - Rc.mu(1:p), Zf(:, p+1:end) - Rc.mu(p+1:end), ...
                            Sc(1:p, 1:p), Sc(p+1:end, p+1:end), tau, Rc.A, Rc.B);
        est{12} = {Rc.mu, Ai, Bi, true};  TIME(12) = toc(t0);
    end
end
AUC = nan(1, numel(methods));  KAP = AUC;  thr = 2 * gammaincinv(0.99, K / 2);   % chi2_K(0.99)
for j = 1:numel(methods)
    if isempty(est{j}), continue; end
    [mu, A, Bv, rob] = est{j}{:};
    M = (X - mu(1:p)) * A(:, 1:K) - (Y - mu(p+1:end)) * Bv(:, 1:K);
    if rob, s = 1.4826 * mad(M, 1); else, s = std(M, 1); end
    T = sum((M ./ s).^2, 2);
    AUC(j) = auc_score(T(lab), ch(lab));
    pred = T(lab) > thr;  tr = ch(lab);
    po = mean(pred == tr);  pe = mean(pred) * mean(tr) + mean(~pred) * mean(~tr);  KAP(j) = (po - pe) / (1 - pe);
end
fprintf('%s: AUC %s\n', name, sprintf('%.3f ', AUC));
save(fn, 'name', 'methods', 'AUC', 'KAP', 'TIME', 'est', 'alpha', 'tau', 'p', 'q', 'K', 'n', '-v7');
end
