function cd_figure(name, datadir, b0dir, outdir, show, rgb, step, ppdir)
%CD_FIGURE  Panels of the change-detection figure of the paper for one scene, from the fit saved by
%   cd_run: colour composites of the two dates, the reference map, and the detection map of each method
%   in show at the chi2_K(0.99) threshold, written as <outdir>/<name>_<panel>.png, the composites as .jpg.  The statistic, the
%   robust scales and the threshold are those of cd_run, so the maps match Tables tab:cd and
%   tab:sm-cd-kappa.  Colours on labelled pixels: white = detected change, black = correctly unchanged,
%   red = false alarm, green = missed change; unlabelled pixels are grey.
%   show (default {'CCA','IR-MAD','FMCD','RCCA','IRCCA'}), rgb = bands of the composites, [3 2 1] for the
%   natural-colour composites of Canada_L8 in the paper (default
%   [4 3 2] when there are at least four bands), step = keep every step-th row and column (default 1).
%   ppdir (optional): folder of the cd_run_ccapp results.  Its ccaPP-S and ccaPP-M fits, with the
%   MAD-scaled variates of Table tab:cd, are then added to the methods that show can name.
%   Example:  cd_figure('Canada_L8', '../data', 'results/change_detection', 'figures/cd')
%   Paper figure (two dates, reference, and all ten methods, every third pixel):
%   cd_figure('Canada_L8', '../data', 'results/change_detection', 'figures/cd', {'CCA','IR-MAD','FMCD','S','MM', ...
%             'RAR-LTS','ccaPP-S','ccaPP-M','RCCA','IRCCA'}, [3 2 1], 3, 'results/change_detection_ccapp')
if nargin < 5 || isempty(show), show = {'CCA', 'IR-MAD', 'FMCD', 'RCCA', 'IRCCA'}; end
if nargin < 7 || isempty(step), step = 1; end
here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..', 'common'));
if ~exist(outdir, 'dir'), mkdir(outdir); end
[IX, IY, CH, LAB] = load_scene(name, datadir);
[H, W, p] = size(IX);  q = size(IY, 3);  K = min(p, q);
if nargin < 6 || isempty(rgb), if p >= 4, rgb = [4 3 2]; else, rgb = 1:3; end, end
L = load(fullfile(b0dir, sprintf('cd_%s.mat', name)));
if nargin >= 8 && ~isempty(ppdir)                            % ccaPP fits of cd_run_ccapp
    P = load(fullfile(ppdir, sprintf('cd_ccapp_%s.mat', name)));
    for j = 1:numel(P.methods)                               % replace the cd_run entries of the same name
        i = find(strcmp(L.methods, P.methods{j}), 1);  if isempty(i), i = numel(L.methods) + 1; end
        L.methods{i} = P.methods{j};  L.AUC(i) = P.AUC(j);  L.KAP(i) = P.KAP(j);
        if isempty(P.A{j}), L.est{i} = {}; else, L.est{i} = {P.muP, P.A{j}, P.B{j}, true}; end
    end
end
X = reshape(IX, [], p);  Y = reshape(IY, [], q);
thr = 2 * gammaincinv(0.99, K / 2);                          % chi2_K(0.99), as in cd_run
rr = 1:step:H;  cc = 1:step:W;
save_png = @(I, tag) imwrite(I(rr, cc, :), fullfile(outdir, sprintf('%s_%s.png', name, tag)));
save_jpg = @(I, tag) imwrite(I(rr, cc, :), fullfile(outdir, sprintf('%s_%s.jpg', name, tag)), 'Quality', 90);
save_jpg(stretch(IX(:, :, rgb)), 'date1');
save_jpg(stretch(IY(:, :, rgb)), 'date2');
R = 0.45 * ones(H, W, 3);  R = paint(R, LAB & ~CH, [0 0 0]);  R = paint(R, LAB & CH, [1 1 1]);
save_png(R, 'reference');
fprintf('%s: %d x %d pixels, d_x = %d, d_y = %d, threshold %.2f\n', name, H, W, p, q, thr);
for i = 1:numel(show)
    j = find(strcmp(L.methods, show{i}));
    if isempty(j) || isempty(L.est{j}), fprintf('  %s not available\n', show{i}); continue; end
    [mu, A, Bv, rob] = L.est{j}{:};
    M = (X - mu(1:p)) * A(:, 1:K) - (Y - mu(p+1:end)) * Bv(:, 1:K);
    if rob, s = 1.4826 * mad(M, 1); else, s = std(M, 1); end
    D = reshape(sum((M ./ s).^2, 2) > thr, H, W);
    C = repmat(0.3 + 0.4 * D, 1, 1, 3);
    C = paint(C, LAB & D & CH, [1 1 1]);  C = paint(C, LAB & ~D & ~CH, [0 0 0]);
    C = paint(C, LAB & D & ~CH, [0.85 0.1 0.1]);  C = paint(C, LAB & ~D & CH, [0.1 0.7 0.2]);
    save_png(C, lower(regexprep(show{i}, '[^A-Za-z]', '')));
    fp = mean(D(LAB & ~CH));  fn = mean(~D(LAB & CH));
    fprintf('  %-6s AUC %.3f  kappa %.3f  false alarms %.3f  missed %.3f\n', show{i}, L.AUC(j), L.KAP(j), fp, fn);
end
end

function C = paint(C, m, col)
for k = 1:3, Ck = C(:, :, k);  Ck(m) = col(k);  C(:, :, k) = Ck; end
end

function I = stretch(I)            % 2%-98% linear stretch per band
I = double(I);
for k = 1:size(I, 3)
    v = I(:, :, k);  lo = prctile(v(:), 2);  hi = prctile(v(:), 98);
    I(:, :, k) = min(max((v - lo) / max(hi - lo, eps), 0), 1);
end
end
