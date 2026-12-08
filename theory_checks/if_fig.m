function if_fig(scfile, outfile)
%IF_FIG  Figure if_rho1.pdf of section SM6: influence function of rho_1 at the Gaussian model, d_x = d_y = 5,
%   rho_1 = 0.9.  Lines: theory (Proposition 4.6 for RCCA, classical influence function for CCA).
%   Markers: sensitivity curves from if_check('sc', ...), saved in scfile.  MATLAB or Octave.
%   if_fig('../results/theory_checks/if_sc.mat', 'if_rho1.pdf')
L = load(scfile);  D = L.res;  a = D.alpha;  p = 5;  m = 10;  c = (1 - a) / a;  rho = 0.9;
S = eye(m);  S(1:p, p+1:end) = diag([0.9 0.6 0.3 0 0]);  S(p+1:end, 1:p) = diag([0.9 0.6 0.3 0 0]);
cR = [37 125 224] / 255;  cC = [140 140 140] / 255;  fs = 9;
dir = [1 -1; 1 1; 1 0];  titles = {'x_1 = t,  y_1 = -t', 'x_1 = y_1 = t', 'x_1 = t,  y_1 = 0'};
f = figure('Units', 'centimeters', 'Position', [2 2 16 6.8], 'Color', 'w');
t = linspace(0, 12, 400);  k = D.T <= 12;
for j = 1:3
    ax = axes('Units', 'normalized', 'Position', [0.08 + (j - 1) * 0.31, 0.36, 0.27, 0.55]);  hold(ax, 'on');
    d0 = zeros(numel(t), m);  d0(:, 1) = dir(j, 1) * t;  d0(:, p + 1) = dir(j, 2) * t;
    z2 = sum((d0 / S) .* d0, 2)';  u = d0(:, 1)';  v = d0(:, p + 1)';
    ifc = u .* v - rho * (u.^2 + v.^2) / 2;  lam = a^(-(m / 2 + 2)) * exp(-c * z2 / 2);
    plot(ax, [0 12], [0 0], '-', 'Color', [0.85 0.85 0.85], 'LineWidth', 0.8);
    plot(ax, t, ifc, '--', 'Color', cC, 'LineWidth', 1.6);
    plot(ax, t, lam .* ifc, '-', 'Color', cR, 'LineWidth', 2);
    plot(ax, D.T(k), D.SC_CCA(j, k), 's', 'Color', cC, 'MarkerSize', 5, 'MarkerFaceColor', 'w', 'LineWidth', 1.1);
    plot(ax, D.T(k), D.SC_RCCA(j, k), 'o', 'Color', cR, 'MarkerSize', 5, 'MarkerFaceColor', 'w', 'LineWidth', 1.2);
    set(ax, 'XLim', [0 12], 'XTick', 0:2:12, 'YLim', [-4 4], 'YTick', -4:2:4, 'FontSize', fs, 'Box', 'off', ...
        'TickDir', 'out', 'YGrid', 'on', 'GridColor', [0.88 0.88 0.88], 'GridAlpha', 1);
    if j > 1, set(ax, 'YTickLabel', {}); else, ylabel(ax, 'influence on \rho_1', 'FontSize', fs); end
    xlabel(ax, 't', 'FontSize', fs);  title(ax, titles{j}, 'FontSize', fs, 'FontWeight', 'normal');
end
% legend drawn by hand so that MATLAB and Octave give the same layout
lax = axes('Units', 'normalized', 'Position', [0.2 0.0 0.7 0.15], 'Visible', 'off', 'XLim', [0 2], 'YLim', [0 2]);
hold(lax, 'on');
lab = {sprintf('RCCA, \\alpha = %.1f, theory', a), 'RCCA, sensitivity curve', 'CCA, theory', 'CCA, sensitivity curve'};
for i = 1:4
    x = 1 - mod(i, 2);  y = 1.45 - 0.9 * (i > 2);     % RCCA in row 1, CCA in row 2
    switch i
        case 1, plot(lax, x + [0.02 0.18], [y y], '-', 'Color', cR, 'LineWidth', 2);
        case 2, plot(lax, x + 0.10, y, 'o', 'Color', cR, 'MarkerSize', 5, 'MarkerFaceColor', 'w', 'LineWidth', 1.2);
        case 3, plot(lax, x + [0.02 0.18], [y y], '--', 'Color', cC, 'LineWidth', 1.6);
        case 4, plot(lax, x + 0.10, y, 's', 'Color', cC, 'MarkerSize', 5, 'MarkerFaceColor', 'w', 'LineWidth', 1.1);
    end
    text(lax, x + 0.22, y, lab{i}, 'FontSize', fs - 1, 'VerticalAlignment', 'middle');
end
set(f, 'PaperUnits', 'centimeters');  pp = get(f, 'Position');
set(f, 'PaperSize', pp(3:4), 'PaperPosition', [0 0 pp(3:4)]);
print(f, outfile, '-dpdf');  fprintf('wrote %s\n', outfile);
end
