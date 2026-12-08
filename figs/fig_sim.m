function fig_sim(csvfiles, outdir)
%FIG_SIM  Main-text simulation figures from expA_collect summaries (MATLAB or Octave).
%   fig_sim({'../results/expA/expA_summary_p10.csv', '../results/expA/expA_summary_p20.csv', ...
%            '../results/expA/expA_summary_hgrid.csv'}, '.')
%   writes sim_h.pdf   : mean angle of ahat_k against the contamination level h, d_x = d_y = 10, n = 2000,
%                        point mass and asymmetric high-variance contamination (settings 5-7 and 38-43);
%          sim_dim.pdf : excess mean angle over the oracle for each contamination type at n = 2000,
%                        d_x = d_y = 10 (filled) and 20 (open).
if ischar(csvfiles), csvfiles = {csvfiles}; end
if nargin < 2, outdir = '.'; end
D = read_summary(csvfiles);
% fixed method order and colours: RCCA and IRCCA take the first two categorical slots, the competitors
% the next six, classical CCA is grey and the oracle black
M   = {'RCCA', 'IRCCA', 'FMCD', 'S', 'MM', 'ccaPP-S', 'ccaPP-M', 'RAR-LTS', 'CCA', 'Oracle'};
lab = {'RCCA', 'IRCCA', 'FMCD', 'S', 'MM', 'ccaPP (Sp.)', 'ccaPP (M)', 'RAR-LTS', 'CCA', 'Oracle'};
hex = {'257de0', 'f47230', '00b894', 'f2a600', 'ee7fac', '008a17', '6a4ce2', 'ec4647', '8c8c8c', '000000'};
C = cellfun(@(h) [hex2dec(h(1:2)) hex2dec(h(3:4)) hex2dec(h(5:6))] / 255, hex, 'UniformOutput', false);
mk  = {'o', 's', 'd', '^', 'v', '>', '<', 'x', '+', 'none'};
lw  = [1.6 1.6 1.0 1.0 1.0 1.0 1.0 1.0 1.0 1.2];
fs = 10;  fl = 10;  ft = 11;   % axes, legend and panel-title font sizes in pt
W = 15.62;                      % figure width = \textwidth of the SIAM class (6.151 in), so the sizes print as set

%% Figure 1: angle against h
f1 = figure('Units', 'centimeters', 'Position', [2 2 W 7.8], 'Color', 'w');
conts = {'pm', 'ht'};  titles = {'Point mass', 'Asymmetric high variance'};
H = [0 5 10 15 20];  hl = zeros(1, numel(M));
for c = 1:2
    ax = axes('Units', 'normalized', 'Position', [0.085 + (c - 1) * 0.48, 0.35, 0.40, 0.54]);  hold(ax, 'on');
    for j = numel(M):-1:1          % draw the competitors first, RCCA and IRCCA on top
        y = nan(size(H));
        for i = 1:numel(H)
            if H(i) == 0, cc = 'none'; else, cc = conts{c}; end
            k = find([D.p] == 10 & [D.n] == 2000 & [D.K0] == 5 & strcmp({D.cont}, cc) & ...
                     abs([D.h] - H(i) / 100) < 1e-9 & strcmp({D.method}, M{j}));
            if ~isempty(k), y(i) = D(k(1)).meanA; end
        end
        ls = '-';  if strcmp(M{j}, 'Oracle'), ls = '--'; end
        hl(j) = plot(ax, H, y, 'LineStyle', ls, 'Color', C{j}, 'LineWidth', lw(j), 'Marker', mk{j}, ...
                     'MarkerSize', 5, 'MarkerFaceColor', mfc(j, C{j}));
    end
    set(ax, 'XLim', [-1 21], 'XTick', H, 'YLim', [10 75], 'YTick', 10:10:70, 'FontSize', fs, 'Box', 'off', ...
        'TickDir', 'out', 'YGrid', 'on', 'GridColor', [0.85 0.85 0.85], 'GridAlpha', 1);
    xlabel(ax, 'contamination level h (%)', 'FontSize', fs);
    if c == 1, ylabel(ax, 'mean angle (degrees)', 'FontSize', fs); end
    title(ax, titles{c}, 'FontSize', ft, 'FontWeight', 'normal');
end
% legend drawn by hand (5 columns x 2 rows) so that MATLAB and Octave give the same layout
lax = axes('Units', 'normalized', 'Position', [0.07 0.0 0.89 0.14], 'Visible', 'off', 'XLim', [0 5], 'YLim', [0 2]);
hold(lax, 'on');
for j = 1:numel(M)
    col = mod(j - 1, 5);  row = 1.45 - 0.9 * floor((j - 1) / 5);
    ls = '-';  if strcmp(M{j}, 'Oracle'), ls = '--'; end
    plot(lax, col + [0.02 0.26], [row row], 'LineStyle', ls, 'Color', C{j}, 'LineWidth', lw(j));
    plot(lax, col + 0.14, row, 'Marker', mk{j}, 'MarkerSize', 5, 'Color', C{j}, 'MarkerFaceColor', mfc(j, C{j}), 'LineStyle', 'none');
    text(lax, col + 0.32, row, lab{j}, 'FontSize', fl, 'VerticalAlignment', 'middle');
end
save_pdf(f1, fullfile(outdir, 'sim_h.pdf'));

%% Figure 2: excess angle over the oracle, d = 10 and d = 20, n = 2000
f2 = figure('Units', 'centimeters', 'Position', [2 2 W 9.0], 'Color', 'w');
conts = {'none', 'pm', 'ht', 'lev'};  titles = {'None', 'Point mass', 'High variance', 'One-view leverage'};
Mr = M(1:9);  nr = numel(Mr);
for c = 1:4
    ax = axes('Units', 'normalized', 'Position', [0.16 + (c - 1) * 0.208, 0.15, 0.185, 0.76]);  hold(ax, 'on');
    for j = 1:nr
        e = nan(1, 2);  dd = [10 20];
        for t = 1:2
            s = find([D.p] == dd(t) & [D.n] == 2000 & [D.K0] == 5 & strcmp({D.cont}, conts{c}));
            km = s(strcmp({D(s).method}, Mr{j}));  ko = s(strcmp({D(s).method}, 'Oracle'));
            if ~isempty(km) && ~isempty(ko), e(t) = D(km(1)).meanA - D(ko(1)).meanA; end
        end
        yy = nr + 1 - j;
        plot(ax, e, [yy yy], '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 1);
        plot(ax, e(1), yy, 'Marker', 'o', 'MarkerSize', 6.5, 'Color', C{j}, 'MarkerFaceColor', C{j}, 'LineStyle', 'none');
        plot(ax, e(2), yy, 'Marker', 'o', 'MarkerSize', 6.5, 'Color', C{j}, 'MarkerFaceColor', 'w', 'LineWidth', 1.2, 'LineStyle', 'none');
    end
    set(ax, 'YLim', [0.4 nr + 0.6], 'YTick', 1:nr, 'XLim', [-2 50], 'XTick', 0:10:50, 'FontSize', fs, ...
        'Box', 'off', 'TickDir', 'out', 'XGrid', 'on', 'GridColor', [0.85 0.85 0.85], 'GridAlpha', 1);
    if c == 1, set(ax, 'YTickLabel', fliplr(lab(1:nr))); else, set(ax, 'YTickLabel', {}); end
    title(ax, titles{c}, 'FontSize', ft, 'FontWeight', 'normal');
end
tax = axes('Units', 'normalized', 'Position', [0 0 1 0.06], 'Visible', 'off', 'XLim', [0 1], 'YLim', [0 1]);
hold(tax, 'on');
text(tax, 0.555, 0.45, 'mean angle minus oracle (degrees)', 'FontSize', fs, 'HorizontalAlignment', 'center');
% key for the two dimensions, bottom left: filled d_x = d_y = 10, open d_x = d_y = 20
plot(tax, 0.02, 0.45, 'Marker', 'o', 'MarkerSize', 6.5, 'Color', 'k', 'MarkerFaceColor', 'k', 'LineStyle', 'none');
text(tax, 0.032, 0.45, 'd_x = d_y = 10', 'FontSize', fl, 'VerticalAlignment', 'middle');
plot(tax, 0.17, 0.45, 'Marker', 'o', 'MarkerSize', 6.5, 'Color', 'k', 'MarkerFaceColor', 'w', 'LineWidth', 1.2, 'LineStyle', 'none');
text(tax, 0.182, 0.45, 'd_x = d_y = 20', 'FontSize', fl, 'VerticalAlignment', 'middle');
save_pdf(f2, fullfile(outdir, 'sim_dim.pdf'));
end

function c = mfc(j, col)
if j <= 2, c = col; else, c = 'w'; end    % filled markers for RCCA and IRCCA only
end

function save_pdf(f, fn)
set(f, 'PaperUnits', 'centimeters');  p = get(f, 'Position');
set(f, 'PaperSize', p(3:4), 'PaperPosition', [0 0 p(3:4)]);
print(f, fn, '-dpdf');  fprintf('wrote %s\n', fn);
end

function D = read_summary(files)
D = struct('set', {}, 'p', {}, 'n', {}, 'K0', {}, 'cont', {}, 'h', {}, 'method', {}, 'meanA', {});
for f = 1:numel(files)
    if ~exist(files{f}, 'file'), warning('missing %s', files{f}); continue; end
    fid = fopen(files{f}, 'r');  fgetl(fid);
    while true
        l = fgetl(fid);  if ~ischar(l), break; end
        c = strsplit(l, ',');
        D(end+1) = struct('set', str2double(c{1}), 'p', str2double(c{2}), 'n', str2double(c{3}), ...
            'K0', str2double(c{4}), 'cont', c{5}, 'h', str2double(c{6}), 'method', c{7}, ...
            'meanA', str2double(c{9})); %#ok<AGROW>
    end
    fclose(fid);
end
end
