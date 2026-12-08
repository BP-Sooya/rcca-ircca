function cd_sub20k_table(resdir, b0dir, outdir)
%CD_SUB20K_TABLE  Table of the 20000-pixel control (cd_sub20k): AUC of RCCA and IRCCA fitted on all
%   (or 300000) pixels and on the 20000 pixels of the competitors, next to FMCD and S from cd_run, and
%   the computing times.  Writes outdir/sub20k_auc.csv and outdir/sub20k_auc.tex (rows for a table body).
%   Example: cd_sub20k_table('results/change_detection_sub20k', 'results/change_detection', 'tables_cd')
scenes = {'Taizhou', 'Nanjing', 'Hyperion10', 'Hyperion20', 'Hyperion40', 'Alaska_L5', 'Bastrop_L5_ALI', ...
          'Canada_L8', 'Gloucester_1_Spot', 'Machadinho_dOeste_L5', 'Mulargia_L5', 'Omodeo_L8'};
if ~exist(outdir, 'dir'), mkdir(outdir); end
fc = fopen(fullfile(outdir, 'sub20k_auc.csv'), 'w');
fprintf(fc, 'scene,n_fit,FMCD,S,RCCA_full,RCCA_20k,IRCCA_full,IRCCA_20k,t_S,t_RCCA_full,t_RCCA_20k,t_IRCCA_full,t_IRCCA_20k\n');
ft = fopen(fullfile(outdir, 'sub20k_auc.tex'), 'w');
D = nan(numel(scenes), 6);
for i = 1:numel(scenes)
    f = fullfile(resdir, sprintf('cd_sub20k_%s.mat', scenes{i}));
    if ~exist(f, 'file'), continue; end
    R = load(f);  B = load(fullfile(b0dir, sprintf('cd_%s.mat', scenes{i})));
    jF = find(strcmp(B.methods, 'FMCD'));  jS = find(strcmp(B.methods, 'S'));
    D(i, :) = [B.AUC(jF) B.AUC(jS) R.AUC(1) R.AUC(3) R.AUC(2) R.AUC(4)];
    t = R.TIME;
    fprintf(fc, '%s,%d,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.1f,%.1f,%.1f,%.1f,%.1f\n', scenes{i}, R.nfit, D(i, :), ...
            t(1), t(2), t(4), t(3), t(5));
    fprintf(ft, '%s & %d & %.3f & %.3f & %.3f & %.3f & %.3f & %.3f \\\\\n', strrep(scenes{i}, '_', '\_'), ...
            R.nfit, D(i, :));
end
fclose(fc);  fclose(ft);
ok = all(isfinite(D), 2);
fprintf('max |RCCA 20k - full| = %.4f, max |IRCCA 20k - full| = %.4f over %d scenes\n', ...
        max(abs(D(ok, 4) - D(ok, 3))), max(abs(D(ok, 6) - D(ok, 5))), sum(ok));
end
