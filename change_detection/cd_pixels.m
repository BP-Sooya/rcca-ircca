function [fit, sub] = cd_pixels(name, n, b, idxdir)
%CD_PIXELS  Pixels of a change-detection scene (or of its bootstrap resample b) used to fit the methods:
%   fit, all n pixels or 300000 random ones when n is larger (CCA, IR-MAD, RCCA, IRCCA), and sub, 20000
%   random pixels (the S start, FMCD, S, MM, RAR-LTS, ccaPP).  For the original image (b = 0) and a
%   folder idxdir, both are read from the files idxdir/<scene>.txt (sub) and idxdir/<scene>_fit.txt
%   (fit, only for n > 300000), so that every software gives the pixels of the paper's tables; the
%   Hyperion scenes with d = 10, 20, 40 share Hyperion.txt.  Otherwise they are drawn with seed 828803 + b.
if nargin > 3 && ~isempty(idxdir) && b == 0
    base = name;  if strncmp(name, 'Hyperion', 8), base = 'Hyperion'; end
    sub = dlmread(fullfile(idxdir, [base '.txt']));  sub = sub(:)';
    if n > 3e5, fit = dlmread(fullfile(idxdir, [base '_fit.txt']));  fit = fit(:)'; else, fit = 1:n; end
    if max([sub fit]) > n, error('cd_pixels: index files of %s do not match the scene size', name); end
    return
end
rs2 = RandStream('mt19937ar', 'Seed', 828803 + b);
if n > 3e5, fit = randperm(rs2, n, 3e5); else, fit = 1:n; end
sub = randperm(rs2, n, min(n, 2e4));
end
