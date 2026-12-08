function cd_tables(b0dir, ccappdir, outdir)
%CD_TABLES  LaTeX bodies of the change-detection tables of the supplement from the cd_run results
%   (b0dir) and the ccaPP results of cd_run_ccapp (ccappdir): cd_auc.tex (AUC, tab:cd) and cd_kappa.tex
%   (Cohen's kappa at the chi2_K(0.99) threshold, tab:sm-cd-kappa).  The best value of a row is in bold,
%   computed before rounding.  The mean rank of a method is taken over the scenes where it is available,
%   ranking among the methods available in that scene, with ties given the average rank.  Also prints how
%   far RCCA and IRCCA from the FMCD start are from those from the S start, and the computing times.
%   Example: cd_tables('results/change_detection', 'results/change_detection_ccapp', 'tables')
if ~exist(outdir, 'dir'), mkdir(outdir); end
sc  = {'Taizhou', 'Nanjing', 'Hyperion10', 'Hyperion20', 'Hyperion40', 'Mulargia_L5', 'Omodeo_L8', ...
       'Alaska_L5', 'Machadinho_dOeste_L5', 'Bastrop_L5_ALI', 'Gloucester_1_Spot', 'Canada_L8'};
lab = {'Taizhou', 'Nanjing', 'Hyperion ($d=10$)', 'Hyperion ($d=20$)', 'Hyperion ($d=40$)', 'Mulargia', ...
       'Omodeo', 'Alaska', 'Machadinho', 'Bastrop', 'Gloucester', 'Canada'};
M   = {'CCA', 'IR-MAD', 'FMCD', 'S', 'MM', 'RAR-LTS', 'ccaPP-S', 'ccaPP-M', 'RCCA', 'IRCCA'};
hdr = {'CCA', 'IR-MAD', 'FMCD', 'S', 'MM', 'RAR-LTS', 'ccaPP (Sp.)', 'ccaPP (M)', 'RCCA', 'IRCCA'};
AUC = nan(numel(sc), numel(M));  KAP = AUC;  dS = nan(numel(sc), 4);  TM = [];
for i = 1:numel(sc)
    f = fullfile(b0dir, sprintf('cd_%s.mat', sc{i}));
    if ~exist(f, 'file'), fprintf('missing %s\n', f); continue; end
    L = load(f);
    for j = 1:numel(M)
        k = find(strcmp(L.methods, M{j}));
        if ~isempty(k), AUC(i, j) = L.AUC(k);  KAP(i, j) = L.KAP(k); end
    end
    g = fullfile(ccappdir, sprintf('cd_ccapp_%s.mat', sc{i}));
    if exist(g, 'file')
        C = load(g);  AUC(i, 7:8) = C.AUC;  KAP(i, 7:8) = C.KAP;
    end
    ix = @(m) find(strcmp(L.methods, m));
    dS(i, :) = [L.AUC(ix('RCCA-FMCD')) - L.AUC(ix('RCCA')), L.AUC(ix('IRCCA-FMCD')) - L.AUC(ix('IRCCA')), ...
                L.KAP(ix('RCCA-FMCD')) - L.KAP(ix('RCCA')), L.KAP(ix('IRCCA-FMCD')) - L.KAP(ix('IRCCA'))];
    TM(end+1, :) = [i L.n L.TIME]; %#ok<AGROW>
end
write_table(fullfile(outdir, 'cd_auc.tex'), AUC, lab, hdr);
write_table(fullfile(outdir, 'cd_kappa.tex'), KAP, lab, hdr);
fprintf('FMCD start minus S start, per scene (AUC RCCA, AUC IRCCA, kappa RCCA, kappa IRCCA):\n');
for i = 1:numel(sc), fprintf('  %-22s %+.4f %+.4f %+.4f %+.4f\n', sc{i}, dS(i, :)); end
fprintf('computing time in seconds (n; CCA IR-MAD FMCD S MM RAR-LTS RCCA IRCCA RCCA-FMCD IRCCA-FMCD):\n');
for r = 1:size(TM, 1)
    fprintf('  %-22s %8d  %s\n', sc{TM(r, 1)}, TM(r, 2), sprintf('%7.1f', TM(r, 2 + [1:8 11 12])));
end
end

function write_table(fn, V, lab, hdr)
[nr, nm] = size(V);  R = nan(nr, nm);
for i = 1:nr
    a = find(isfinite(V(i, :)));
    R(i, a) = tiedrank_desc(V(i, a));
end
mr = nan(1, nm);  for j = 1:nm, mr(j) = mean(R(isfinite(R(:, j)), j)); end
fid = fopen(fn, 'w');
fprintf(fid, '\\begin{tabular}{l*{%d}{c}}\n\\toprule\nScene', nm);
fprintf(fid, ' & %s', hdr{:});  fprintf(fid, '\\\\\n\\midrule\n');
for i = 1:nr
    fprintf(fid, '%s', lab{i});  best = max(V(i, :));
    for j = 1:nm
        if ~isfinite(V(i, j)), fprintf(fid, ' & --');
        elseif V(i, j) == best, fprintf(fid, ' & \\textbf{%.3f}', V(i, j));
        else, fprintf(fid, ' & %.3f', V(i, j)); end
    end
    fprintf(fid, '\\\\\n');
end
fprintf(fid, '\\midrule\nMean rank');  fprintf(fid, ' & %.1f', mr);
fprintf(fid, '\\\\\n\\bottomrule\n\\end{tabular}\n');  fclose(fid);
fprintf('wrote %s, mean ranks %s\n', fn, sprintf('%.2f ', mr));
end

function r = tiedrank_desc(v)   % rank 1 = largest value, ties get the average rank
r = zeros(size(v));
for i = 1:numel(v), r(i) = sum(v > v(i)) + (sum(v == v(i)) + 1) / 2; end
end
