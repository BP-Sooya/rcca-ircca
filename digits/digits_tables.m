function digits_tables(resdir, outdir)
%DIGITS_TABLES  LaTeX table bodies of the digits experiment from digits_run outputs digits_eps*.mat:
%   digits_sub.tex : main-text Table (tab:digits), largest principal angle between the subspaces of
%                    ahat_1..ahat_3 and of the target, mean over replicates, best non-oracle value in bold;
%   digits_k3.tex  : supplement, angle of ahat_3 alone (the first two directions are fixed only as a plane).
%   Also prints the largest Monte Carlo standard error of each table.
%   digits_tables('../results/digits', '../results/digits')
if nargin < 2, outdir = resdir; end
E = [0 0.1 0.2 0.3];
M   = {'Oracle', 'CCA', 'FMCD', 'S', 'MM', 'ccaPP-S', 'ccaPP-M', 'RAR-LTS', 'RCCA', 'IRCCA'};
lab = {'Oracle', 'CCA', 'FMCD', 'S', 'MM', 'ccaPP (Spearman)', 'ccaPP (M)', 'RAR-LTS', 'RCCA', 'IRCCA'};
S = nan(numel(M), numel(E));  SE = S;  A3 = S;  SE3 = S;  nf = zeros(numel(M), numel(E));
for e = 1:numel(E)
    L = load(fullfile(resdir, sprintf('digits_eps%.2f.mat', E(e))));
    for j = 1:numel(M)
        c = find(strcmp(L.methods, M{j}));
        s = L.SUB(:, c);  a = L.ANG(:, 3, c);  ok = isfinite(s);  nf(j, e) = sum(~ok);
        S(j, e) = mean(s(ok));  SE(j, e) = std(s(ok)) / sqrt(sum(ok));
        A3(j, e) = mean(a(ok));  SE3(j, e) = std(a(ok)) / sqrt(sum(ok));
    end
end
write(fullfile(outdir, 'digits_sub.tex'), S, lab);  write(fullfile(outdir, 'digits_k3.tex'), A3, lab);
fprintf('max MC s.e.: subspace %.2f, k=3 %.2f;  failed fits per method and eps:\n', max(SE(:)), max(SE3(:)));
for j = 1:numel(M), fprintf('  %-16s %s\n', lab{j}, sprintf('%d ', nf(j, :))); end
fprintf('subspace angle:\n');  show(S, lab, E);  fprintf('angle of ahat_3:\n');  show(A3, lab, E);
end

function write(fn, T, lab)
fid = fopen(fn, 'w');
for j = 1:numel(lab)
    fprintf(fid, '%s', lab{j});
    for e = 1:size(T, 2)
        best = min(T(2:end, e));
        if j > 1 && abs(T(j, e) - best) < 0.05, fprintf(fid, ' & \\textbf{%.1f}', T(j, e));
        else, fprintf(fid, ' & %.1f', T(j, e)); end
    end
    fprintf(fid, '\\\\\n');
    if j == 1, fprintf(fid, '\\midrule\n'); end
end
fclose(fid);
end

function show(T, lab, E)
fprintf('  %-16s %s\n', '', sprintf('eps=%-5.1f ', E));
for j = 1:numel(lab), fprintf('  %-16s %s\n', lab{j}, sprintf('%-9.1f ', T(j, :))); end
end
