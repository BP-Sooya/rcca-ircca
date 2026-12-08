function fig_digits_pairs(datafile, outprefix)
%FIG_DIGITS_PAIRS  Panels of Figure 3 (section 6.2): the two views of the digits experiment and a systematic mismatch.
%   Each 8 x 8 image (UCI optical recognition of handwritten digits, test set, values 0..16) is split into its
%   left half x (columns 1-4) and right half y (columns 5-8).  A mismatched pair c -> c+1 (mod 10) keeps the left
%   half of a digit c and takes the right half of a digit c+1, outlined in orange.  Panels: clean 3, mismatched 3|4,
%   clean 9, mismatched 9|0, written as <outprefix>1.pdf, ..., <outprefix>4.pdf.  Each panel is printed at the size
%   it has in the paper, 0.23\textwidth = 3.59 cm wide, so the 10 pt labels x and y print at 10 pt.  The panel
%   captions are set in LaTeX.
%   fig_digits_pairs('optdigits_tes.csv', 'digits_pair')     (MATLAB or Octave)
if nargin < 1 || isempty(datafile), datafile = fullfile(fileparts(mfilename('fullpath')), 'optdigits_tes.csv'); end
if nargin < 2, outprefix = 'digits_pair'; end
D = csvread(datafile);  lab = D(:, end);  I = D(:, 1:64);
img = @(c) reshape(I(find(lab == c, 1), :), 8, 8)';          % row-major 8 x 8
P = {{img(3), img(3)}, {img(3), img(4)}, {img(9), img(9)}, {img(9), img(0)}};
cO = [244 114 48] / 255;  fs = 10;  W = 3.59;  H = 3.75;
for j = 1:4
    f = figure('Units', 'centimeters', 'Position', [2 2 W H], 'Color', 'w');
    L = P{j}{1}(:, 1:4);  R = P{j}{2}(:, 5:8);
    G = [L, nan(8, 1), R];                                  % blank gap column 5
    ax = axes('Units', 'normalized', 'Position', [0.03 0.17 0.94 0.81]);
    hold(ax, 'on');  set(ax, 'YDir', 'reverse');  axis(ax, 'off');
    for r = 1:8                                             % pixels drawn as vector patches (prints in Octave and MATLAB)
        for c = 1:9
            if isnan(G(r, c)) || G(r, c) == 0, continue; end
            v = 1 - G(r, c) / 16;
            patch(ax, c + [-0.5 0.5 0.5 -0.5], r + [-0.5 -0.5 0.5 0.5], [v v v], 'EdgeColor', 'none');
        end
    end
    rectangle(ax, 'Position', [0.5 0.5 4 8], 'EdgeColor', [0.4 0.4 0.4], 'LineWidth', 0.8);
    ec = [0.4 0.4 0.4];  lw = 0.8;  if j == 2 || j == 4, ec = cO;  lw = 1.8; end
    rectangle(ax, 'Position', [5.5 0.5 4 8], 'EdgeColor', ec, 'LineWidth', lw);
    text(ax, 2.5, 8.9, 'x', 'FontSize', fs, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontAngle', 'italic');
    text(ax, 7.5, 8.9, 'y', 'FontSize', fs, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontAngle', 'italic');
    set(ax, 'YLim', [0.5 8.5], 'XLim', [0.5 9.5], 'Clipping', 'off', 'DataAspectRatio', [1 1 1]);
    set(f, 'PaperUnits', 'centimeters');  pp = get(f, 'Position');
    set(f, 'PaperSize', pp(3:4), 'PaperPosition', [0 0 pp(3:4)]);
    fn = sprintf('%s%d.pdf', outprefix, j);  print(f, fn, '-dpdf');  fprintf('wrote %s\n', fn);  close(f);
end
end
