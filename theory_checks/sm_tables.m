function sm_tables(resdir, outdir)
%SM_TABLES  LaTeX table bodies of the supplement from the outputs of if_check and mismatch_sim:
%   if_var.tex       : Table tab:if-var (section SM6), from if_var_p5_a08.mat, if_var_p5_a09.mat, if_var_p10_ess.mat
%   sm_mismatch.tex  : Table tab:sm-mismatch (section SM11), from mismatch.mat
%   sm_tables('../results/theory_checks', '../results/theory_checks')
if nargin < 2, outdir = resdir; end
f = {'if_var_p5_a08', 'if_var_p5_a09', 'if_var_p10_ess'};
fid = fopen(fullfile(outdir, 'if_var.tex'), 'w');
for i = 1:numel(f)
    L = load(fullfile(resdir, [f{i} '.mat']));  r = L.res;
    c = [r.var_ratio_rho; r.se_var_ratio_rho; r.msq_angle_ratio; r.se_msq_angle_ratio];
    fprintf(fid, '$%d$ & $%.3g$ & %.3f & %.3f', r.m, round(1000 * r.alpha) / 1000, r.ESS, r.theory);
    for k = 1:3, fprintf(fid, ' & %.3f (%.3f)', c(1, k), c(2, k)); end
    for k = 1:3, fprintf(fid, ' & %.3f (%.3f)', c(3, k), c(4, k)); end
    fprintf(fid, '\\\\\n');
end
fclose(fid);
L = load(fullfile(resdir, 'mismatch.mat'));  R = L.res;
fid = fopen(fullfile(outdir, 'sm_mismatch.tex'), 'w');
N = unique([R.n]);  T = {'random', 'systematic'};
for a = 1:numel(N)
    if a > 1, fprintf(fid, '\\midrule\n'); end
    for t = 1:2
        fprintf(fid, '%d & %s', N(a), T{t});
        s = R([R.n] == N(a) & strcmp({R.type}, T{t}));
        for j = 1:numel(s)
            fprintf(fid, ' & %.1f/%.1f/%.1f (%.2f)', s(j).angle_b, s(j).rho_ratio(3));
        end
        fprintf(fid, '\\\\\n');
    end
end
fclose(fid);
end
