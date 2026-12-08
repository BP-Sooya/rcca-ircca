function fig_sim_perk(csvfile, outdir)
%FIG_SIM_PERK  Supplement figures of the angle of each canonical direction against the contamination level
%   (MATLAB or Octave). They replace the per-direction tables of the supplement (added 2026-12-05).
%   fig_sim_perk('../results/expA_final/expA_summary_all.csv', '../figures_perk')
%   reads the expA_collect summary of the main design, d_x = d_y = 10, n = 2000, K0 = 5, h = 0, 5, ..., 20%,
%   and writes one panel per direction and per figure,
%       sim_perk_a_<c>_k<k>.pdf   c = pm (point mass) or ht (asymmetric high-variance contamination, paper name; code label ht), k = 1, ..., 5,
%   with the mean angle in degrees between ahat_k and e_k against h, plus one shared key
%   sim_perk_legend.pdf. The panel labels (a) to (e) are set in LaTeX, not here.
%   The angles of bhat_k differ from those of ahat_k by at most 1.5 degrees in every cell, so they are not drawn.
%   Colours, markers and line widths are those of fig_sim.m (main-text figures).
if nargin < 2, outdir = '.'; end
if ~exist(outdir, 'dir'), mkdir(outdir); end
[D, hdr] = read_csv(csvfile);
col = @(name) find(strcmp(hdr, name));
M   = {'RCCA', 'IRCCA', 'FMCD', 'S', 'MM', 'ccaPP-S', 'ccaPP-M', 'RAR-LTS', 'CCA', 'Oracle'};
lab = {'RCCA', 'IRCCA', 'FMCD', 'S', 'MM', 'ccaPP (Sp.)', 'ccaPP (M)', 'RAR-LTS', 'CCA', 'Oracle'};
hex = {'257de0', 'f47230', '00b894', 'f2a600', 'ee7fac', '008a17', '6a4ce2', 'ec4647', '8c8c8c', '000000'};
C = cellfun(@(h) [hex2dec(h(1:2)) hex2dec(h(3:4)) hex2dec(h(5:6))] / 255, hex, 'UniformOutput', false);
mk  = {'o', 's', 'd', '^', 'v', '>', '<', 'x', '+', 'none'};
lw  = [1.4 1.4 0.9 0.9 0.9 0.9 0.9 0.9 0.9 1.1];
fs = 9;                       % font size in pt
W = 5.0;  Hc = 4.4;           % panel size in cm, printed at 0.32\textwidth = 5.0 cm, so the sizes print as set
H = [0 5 10 15 20];
sel = str2double(D(:, col('p'))) == 10 & str2double(D(:, col('n'))) == 2000 & str2double(D(:, col('K0'))) == 5;
for v = 'a'
    for cc = {'pm', 'ht'}
        c = cc{1};
        for k = 1:5
            f = figure('Units', 'centimeters', 'Position', [2 2 W Hc], 'Color', 'w');
            ax = axes('Units', 'normalized', 'Position', [0.22 0.27 0.75 0.69]);  hold(ax, 'on');
            for j = numel(M):-1:1            % competitors first, RCCA and IRCCA on top
                y = nan(size(H));
                for i = 1:numel(H)
                    if H(i) == 0, cont = 'none'; else, cont = c; end
                    r = find(sel & strcmp(D(:, col('cont')), cont) & strcmp(D(:, col('method')), M{j}) & ...
                             abs(str2double(D(:, col('h'))) - H(i) / 100) < 1e-9);
                    if isempty(r), error('missing %s %s h=%d', M{j}, cont, H(i)); end
                    y(i) = str2double(D{r(1), col(sprintf('%s%d', v, k))});
                end
                ls = '-';  if strcmp(M{j}, 'Oracle'), ls = '--'; end
                plot(ax, H, y, 'LineStyle', ls, 'Color', C{j}, 'LineWidth', lw(j), 'Marker', mk{j}, ...
                     'MarkerSize', 4, 'MarkerFaceColor', mfc(j, C{j}));
            end
            set(ax, 'XLim', [-1 21], 'XTick', H, 'YLim', [10 82], 'YTick', 20:20:80, 'FontSize', fs, 'Box', 'off', ...
                'TickDir', 'out', 'YGrid', 'on', 'GridColor', [0.85 0.85 0.85], 'GridAlpha', 1);
            xlabel(ax, 'h (%)', 'FontSize', fs);
            if k == 1 || k == 5, ylabel(ax, 'mean angle (degrees)', 'FontSize', fs); end
            save_pdf(f, fullfile(outdir, sprintf('sim_perk_%s_%s_k%d.pdf', v, c, k)));  close(f);
        end
    end
end
% shared key, same size as a panel: two columns of five methods
f = figure('Units', 'centimeters', 'Position', [2 2 W Hc], 'Color', 'w');
lax = axes('Units', 'normalized', 'Position', [0.02 0.27 0.96 0.69], 'Visible', 'off', 'XLim', [0 1.9], 'YLim', [0.5 5.5]);
hold(lax, 'on');
for j = 1:numel(M)
    cx = 0.82 * floor((j - 1) / 5);  ry = 5 - mod(j - 1, 5);
    ls = '-';  if strcmp(M{j}, 'Oracle'), ls = '--'; end
    plot(lax, cx + [0.02 0.24], [ry ry], 'LineStyle', ls, 'Color', C{j}, 'LineWidth', lw(j));
    plot(lax, cx + 0.13, ry, 'Marker', mk{j}, 'MarkerSize', 4, 'Color', C{j}, 'MarkerFaceColor', mfc(j, C{j}), 'LineStyle', 'none');
    text(lax, cx + 0.29, ry, lab{j}, 'FontSize', fs, 'VerticalAlignment', 'middle');
end
save_pdf(f, fullfile(outdir, 'sim_perk_legend.pdf'));  close(f);
end

function c = mfc(j, col)
if j <= 2, c = col; else, c = 'w'; end    % filled markers for RCCA and IRCCA only
end

function save_pdf(f, fn)
set(f, 'PaperUnits', 'centimeters');  p = get(f, 'Position');
set(f, 'PaperSize', p(3:4), 'PaperPosition', [0 0 p(3:4)]);
print(f, fn, '-dpdf');  fprintf('wrote %s\n', fn);
end

function [D, hdr] = read_csv(fn)
fid = fopen(fn, 'r');  hdr = strsplit(fgetl(fid), ',');  D = {};
while true
    l = fgetl(fid);  if ~ischar(l), break; end
    D(end+1, :) = strsplit(l, ',', 'CollapseDelimiters', false); %#ok<AGROW>
end
fclose(fid);
end
