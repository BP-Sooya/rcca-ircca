function expC_ccapp_b0(name, datadir, outdir, idxdir, only)
%EXPC_CCAPP_B0  ccaPP (Spearman and M association, Alfons et al. 2016) on one change-detection scene,
%   original image, fitted on the same 20000 pixels as S and MM in expC_b0 and
%   centred at the coordinatewise median of those pixels.  Saves AUC and kappa at chi2_K(0.99).
%   ccaGrid returns canonical vectors of unit Euclidean length, so the two variates of a pair have
%   different scales.  As for the other methods, where a'Sigma_xx a = b'Sigma_yy b = 1, each variate is
%   scaled to unit robust scale (1.4826 MAD on the 20000 pixels) before the difference is taken, and b is
%   given the sign of the canonical correlation measure.  AUC_raw and KAP_raw are the scores without this
%   scaling (unit-length vectors, as in the runs before 2026-12-04).
%   idxdir (optional, default cd_subsample_idx next to this file): folder or file of the pixel indices,
%   see cd_pixels; empty for a random draw.
%   only (optional): 'ccaS' or 'ccaM' fits and caches that method only, so the two fits can run in
%   parallel; the scores are computed by a call without it.
here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..', 'common'));
fn = fullfile(outdir, sprintf('ccapp_b0_%s.mat', name));
if exist(fn, 'file'), return; end
if ~exist(outdir, 'dir'), mkdir(outdir); end
[IX, IY, CH, LAB] = load_scene(name, datadir);
[H, W, p] = size(IX);  q = size(IY, 3);  K = min(p, q);
X = reshape(IX, [], p);  Y = reshape(IY, [], q);  ch = CH(:);  lab = LAB(:);  Z = [X Y];  n = H * W;
if nargin < 4, idxdir = fullfile(here, 'cd_subsample_idx'); end
[~, sub] = cd_pixels(name, n, 0, idxdir);                % same pixels as expC_b0
Zs = Z(sub, :);
methods = {'ccaPP-S', 'ccaPP-M'};  fld = {'ccaS', 'ccaM'};
if nargin > 4, fld = {only}; end
fits = cell(1, numel(fld));
for j = 1:numel(fld)                                     % one cached R fit per method
    fc = fullfile(outdir, sprintf('fit_%s_%s.mat', fld{j}, name));
    if exist(fc, 'file'), fits{j} = load(fc); continue; end
    o = r_fit(Zs, p, K, fld(j));  e = o.(fld{j});
    save(fc, '-struct', 'e', '-v7');  fits{j} = e;
end
if nargin > 4, return; end
AUC = nan(1, 2);  KAP = AUC;  TIME = AUC;  AUC_raw = AUC;  KAP_raw = AUC;  thr = 2 * gammaincinv(0.99, K / 2);
muP = [median(Zs(:, 1:p)) median(Zs(:, p+1:end))];
Xc = X - muP(1:p);  Yc = Y - muP(p+1:end);
A = cell(1, 2);  B = A;  rho = A;
for j = 1:2
    e = fits{j};  TIME(j) = e.time;
    if ~all(isfinite(e.A(:))), continue; end
    [AUC_raw(j), KAP_raw(j)] = scores(Xc * e.A - Yc * e.B, lab, ch, thr);
    sg = sign(e.rho(:)');  sg(sg == 0) = 1;
    A{j} = e.A ./ (1.4826 * mad(Xc(sub, :) * e.A, 1));
    B{j} = e.B .* sg ./ (1.4826 * mad(Yc(sub, :) * e.B, 1));
    rho{j} = e.rho;
    [AUC(j), KAP(j)] = scores(Xc * A{j} - Yc * B{j}, lab, ch, thr);
end
fprintf('%s: AUC %.3f %.3f (unscaled %.3f %.3f)  kappa %.3f %.3f (unscaled %.3f %.3f)  time %.0f %.0f s\n', ...
        name, AUC, AUC_raw, KAP, KAP_raw, TIME);
save(fn, 'name', 'methods', 'AUC', 'KAP', 'AUC_raw', 'KAP_raw', 'TIME', 'A', 'B', 'rho', 'muP', 'p', 'K', '-v7');
end

function [auc, kap] = scores(M, lab, ch, thr)
s = 1.4826 * mad(M, 1);  T = sum((M ./ s).^2, 2);
auc = auc_score(T(lab), ch(lab));
pred = T(lab) > thr;  tr = ch(lab);
po = mean(pred == tr);  pe = mean(pred) * mean(tr) + mean(~pred) * mean(~tr);  kap = (po - pe) / (1 - pe);
end
