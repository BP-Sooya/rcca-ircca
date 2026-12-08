function fig_sim_alt(altdir, outdir)
%FIG_SIM_ALT  Supplement figures of section SM sim-alt (MATLAB or Octave): other choices of alpha and tau on
%   the same replicates of the main design (d_x = d_y = 10, n = 2000, five nonzero canonical correlations),
%   from sim_alpha_tau (altdir, files alt_set*_chunk*.mat).  They replace the tables of sim_tables_alt.m (2026-12-08).
%   fig_sim_alt('../results/sim_alpha_tau', '../figures_alt')
%   writes one panel per direction and contamination,
%       sim_alt_a_<c>_k<k>.pdf   c = pm (point mass) or ht (asymmetric high-variance contamination), k = 1, ..., 5,
%   with the mean angle in degrees between ahat_k and e_k against h = 0, 5, ..., 20% (h = 0: no contamination),
%   plus one shared key sim_alt_legend.pdf.  The one-view leverage setting (h = 10% only) is given in the text.
%   Panel size, fonts and the RCCA/IRCCA/oracle colours are those of fig_sim_perk.m.
here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..', 'simulation'));
if nargin < 2, outdir = '.'; end
if ~exist(outdir, 'dir'), mkdir(outdir); end
M   = {'Oracle', 'RCCA', 'RCCA-ESS95', 'IRCCA', 'IRCCA-ESS95', 'IRCCA-tau0.1'};
lab = {'Oracle', 'RCCA, ESS 90%', 'RCCA, ESS 95%', 'IRCCA, ESS 90%', 'IRCCA, ESS 95%', 'IRCCA, \tau = 0.1'};
blue = [37 125 224] / 255;  orange = [244 114 48] / 255;  green = [0 138 23] / 255;
C   = {[0 0 0], blue, blue, orange, orange, green};
LS  = {'--', '-', ':', '-', ':', '-'};
mk  = {'none', 'o', 'o', 's', 's', 'd'};
fill = [0 1 0 1 0 0];
lw  = [1.1 1.4 1.4 1.4 1.4 1.1];
fs = 9;  W = 5.0;  Hc = 4.4;  H = [0 5 10 15 20];
sets = struct('pm', [5 38 6 39 40], 'ht', [5 41 7 42 43]);
for cc = {'pm', 'ht'}
    c = cc{1};  S = sets.(c);
    Y = nan(numel(M), 5, numel(H));          % method x k x h
    for i = 1:numel(H)
        A = collect(altdir, S(i));
        for j = 1:numel(M)
            V = A(strcmp(A(:, 1), M{j}), 2);
            if isempty(V), error('missing %s in setting %d', M{j}, S(i)); end
            Y(j, :, i) = mean(cell2mat(V), 1);
        end
    end
    for k = 1:5
        f = figure('Units', 'centimeters', 'Position', [2 2 W Hc], 'Color', 'w');
        ax = axes('Units', 'normalized', 'Position', [0.22 0.27 0.75 0.69]);  hold(ax, 'on');
        for j = numel(M):-1:1
            mf = 'w';  if fill(j), mf = C{j}; end
            plot(ax, H, squeeze(Y(j, k, :))', 'LineStyle', LS{j}, 'Color', C{j}, 'LineWidth', lw(j), ...
                 'Marker', mk{j}, 'MarkerSize', 4, 'MarkerFaceColor', mf);
        end
        yl = [10 60];  if strcmp(c, 'pm'), yl = [10 40]; end
        set(ax, 'XLim', [-1 21], 'XTick', H, 'YLim', yl, 'FontSize', fs, 'Box', 'off', 'TickDir', 'out', ...
            'YGrid', 'on', 'GridColor', [0.85 0.85 0.85], 'GridAlpha', 1);
        xlabel(ax, 'h (%)', 'FontSize', fs);
        if k == 1 || k == 5, ylabel(ax, 'mean angle (degrees)', 'FontSize', fs); end
        save_pdf(f, fullfile(outdir, sprintf('sim_alt_a_%s_k%d.pdf', c, k)));  close(f);
        fprintf('%s k=%d:', c, k);  fprintf(' %.1f', Y(:, k, :));  fprintf('\n');
    end
end
f = figure('Units', 'centimeters', 'Position', [2 2 W Hc], 'Color', 'w');
lax = axes('Units', 'normalized', 'Position', [0.02 0.20 0.96 0.76], 'Visible', 'off', 'XLim', [0 1], 'YLim', [0.5 6.5]);
hold(lax, 'on');
for j = 1:numel(M)
    ry = 7 - j;  mf = 'w';  if fill(j), mf = C{j}; end
    plot(lax, [0.03 0.25], [ry ry], 'LineStyle', LS{j}, 'Color', C{j}, 'LineWidth', lw(j));
    plot(lax, 0.14, ry, 'Marker', mk{j}, 'MarkerSize', 4, 'Color', C{j}, 'MarkerFaceColor', mf, 'LineStyle', 'none');
    text(lax, 0.30, ry, lab{j}, 'FontSize', fs, 'VerticalAlignment', 'middle');
end
save_pdf(f, fullfile(outdir, 'sim_alt_legend.pdf'));  close(f);
end

function S = collect(dirn, si)   % {method, angA row} for every replicate of setting si
F = dir(fullfile(dirn, sprintf('alt_set%03d_chunk*.mat', si)));  S = cell(0, 2);
for i = 1:numel(F)
    L = load(fullfile(dirn, F(i).name));
    for r = L.res, S(end+1, :) = {r.method, r.angA(:)'}; end %#ok<AGROW>
end
end

function save_pdf(f, fn)
set(f, 'PaperUnits', 'centimeters');  p = get(f, 'Position');
set(f, 'PaperSize', p(3:4), 'PaperPosition', [0 0 p(3:4)]);
print(f, fn, '-dpdf');  fprintf('wrote %s\n', fn);
end
