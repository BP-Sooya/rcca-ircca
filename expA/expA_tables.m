function expA_tables(csvfiles, texfile, keep)
%EXPA_TABLES  LaTeX table body (for the supplement) from expA_collect summaries.
%   One row per setting, one column per method; cell = mean angle (degrees) between ahat_k and e_k,
%   averaged over k = 1..K0 and the replicates.  The best method other than the oracle is in bold.
%   Optional keep = list of setting numbers to include (default: all in the files).
%   Example: expA_tables({'results/expA_summary_p10.csv','results/expA_summary_p20.csv'}, 'expA_table.tex')
if ischar(csvfiles), csvfiles = {csvfiles}; end
M  = {'Oracle', 'CCA', 'FMCD', 'S', 'MM', 'ccaPP-S', 'ccaPP-M', 'RAR-LTS', 'RCCA', 'IRCCA'};
D = struct('set', {}, 'p', {}, 'n', {}, 'K0', {}, 'cont', {}, 'h', {}, 'method', {}, 'R', {}, 'meanA', {}, 'seA', {});
for f = 1:numel(csvfiles)
    fid = fopen(csvfiles{f}, 'r');  fgetl(fid);
    while true
        l = fgetl(fid);  if ~ischar(l), break; end
        c = strsplit(l, ',');
        D(end+1) = struct('set', str2double(c{1}), 'p', str2double(c{2}), 'n', str2double(c{3}), ...
            'K0', str2double(c{4}), 'cont', c{5}, 'h', str2double(c{6}), 'method', c{7}, ...
            'R', str2double(c{8}), 'meanA', str2double(c{9}), 'seA', str2double(c{10})); %#ok<AGROW>
    end
    fclose(fid);
end
if nargin >= 3 && ~isempty(keep), D = D(ismember([D.set], keep)); end
cname = struct('none', 'none', 'pm', 'point mass', 'ht', 'heavy tail', 'lev', 'one-view leverage');
sets = unique([D.set]);
% blocks: (p, K0) in order of appearance
key = arrayfun(@(s) sprintf('%d_%d', D(find([D.set] == s, 1)).p, D(find([D.set] == s, 1)).K0), sets, 'UniformOutput', false);
[ukey, ia] = unique(key, 'stable');  %#ok<ASGLU>
fid = fopen(texfile, 'w');
fprintf(fid, '\\begin{tabular}{ll*{%d}{c}}\n\\toprule\n$n$ & contamination', numel(M));
lab = strrep(strrep(M, 'ccaPP-S', 'ccaPP (Sp.)'), 'ccaPP-M', 'ccaPP (M)');
fprintf(fid, ' & %s', lab{:});  fprintf(fid, '\\\\\n');
semax = 0;  Rmin = Inf;
for b = 1:numel(ukey)
    sb = sets(strcmp(key, ukey{b}));  d0 = D(find([D.set] == sb(1), 1));
    nz = {'one', 'two', 'three', 'four', 'five'};
    fprintf(fid, '\\midrule\n\\multicolumn{%d}{l}{\\emph{$d_x=d_y=%d$, %s nonzero canonical correlations}}\\\\\n', ...
            numel(M) + 2, d0.p, nz{d0.K0});
    % order rows by n, then contamination none, pm, ht, lev, then h
    ord = zeros(size(sb));
    for i = 1:numel(sb)
        r = D(find([D.set] == sb(i), 1));
        ord(i) = r.n * 1000 + 100 * find(strcmp(r.cont, {'none', 'pm', 'ht', 'lev'})) + round(100 * r.h);
    end
    [~, o] = sort(ord);  sb = sb(o);
    for s = sb
        rows = D([D.set] == s);  r = rows(1);
        v = nan(1, numel(M));
        for j = 1:numel(M)
            k = find(strcmp({rows.method}, M{j}));
            if ~isempty(k), v(j) = rows(k).meanA;  semax = max(semax, rows(k).seA);  Rmin = min(Rmin, rows(k).R); end
        end
        best = min(v(2:end));
        cn = cname.(r.cont);  if r.h > 0, cn = sprintf('%s, $h=%d\\%%$', cn, round(100 * r.h)); end
        fprintf(fid, '$%d$ & %s', r.n, cn);
        for j = 1:numel(M)
            if isnan(v(j)), fprintf(fid, ' & --');
            elseif j > 1 && v(j) == best, fprintf(fid, ' & \\textbf{%.1f}', v(j));
            else, fprintf(fid, ' & %.1f', v(j)); end
        end
        fprintf(fid, '\\\\\n');
    end
end
fprintf(fid, '\\bottomrule\n\\end{tabular}\n');
fclose(fid);
fprintf('wrote %s (largest standard error %.2f, smallest number of replicates %d)\n', texfile, semax, Rmin);
end
