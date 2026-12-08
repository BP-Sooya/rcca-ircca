function [IX, IY, ch, lab] = load_scene(name, datadir)
%LOAD_SCENE  Change-detection scene as images: IX (H x W x p), IY (H x W x q), changed mask ch (H x W)
%   and labelled mask lab (H x W).  datadir is the project's data/ folder (subfolders Landsat,
%   Hyperion, zenodo_cd).  Names: Taizhou, Nanjing, Hyperion10, Hyperion20, Hyperion40, and the
%   zenodo 8269855 scenes Mulargia_L5, Omodeo_L8, Alaska_L5, Machadinho_dOeste_L5, Canada_L8,
%   Gloucester_1_Spot, Bastrop_L5_ALI.  Preprocessing as described in the paper.
switch name
    case {'Taizhou', 'Nanjing'}
        D = fullfile(datadir, 'Landsat', name);
        if strcmp(name, 'Taizhou')
            f = {'2000TM', '2003TM'};  N = 400;
        else
            f = {'LT51200382000124BJC00_Nanjing', 'LT51200382002193BJC00_Nanjing'};  N = 800;
        end
        IX = rd(fullfile(D, f{1}), N);  IY = rd(fullfile(D, f{2}), N);
        ch = mask(fullfile(D, 'change.bmp'));  un = mask(fullfile(D, 'unchanged.bmp'));
        lab = ch | un;
    case {'Hyperion10', 'Hyperion20', 'Hyperion40'}
        d = sscanf(name, 'Hyperion%d');  D = fullfile(datadir, 'Hyperion');
        A = load(fullfile(D, 'PreImg_2004.mat'));  B = load(fullfile(D, 'PostImg_2007.mat'));
        C = load(fullfile(D, 'Reference_Map_Binary.mat'));
        I1 = double(A.img_2004);  I2 = double(B.img_2007);
        g = split_groups(size(I1, 3), d);
        IX = zeros(size(I1, 1), size(I1, 2), d);  IY = IX;
        for j = 1:d, IX(:, :, j) = mean(I1(:, :, g{j}), 3);  IY(:, :, j) = mean(I2(:, :, g{j}), 3); end
        ch = C.Ref_map_binary == 1;  lab = true(size(ch));
    otherwise   % zenodo 8269855: fields before, after, gt; each band divided by its sd
        S = load(fullfile(datadir, 'zenodo_cd', [name '.mat']));
        IX = double(S.before);  IY = double(S.after);  ch = S.gt > 0;  lab = true(size(ch));
        IX = IX ./ reshape(std(reshape(IX, [], size(IX, 3))), 1, 1, []);
        IY = IY ./ reshape(std(reshape(IY, [], size(IY, 3))), 1, 1, []);
end
end

function I = rd(f, N)       % 6-band uint8 BSQ, as np.fromfile(...).reshape(6, N, N)
fid = fopen(f, 'r');  v = fread(fid, inf, 'uint8=>double');  fclose(fid);
I = permute(reshape(v, N, N, 6), [2 1 3]);   % -> (row, col, band)
end

function m = mask(f)
im = imread(f);
if size(im, 3) > 1, im = im(:, :, 1); end
if islogical(im), m = im; else, m = double(im) > 127; end
end

function g = split_groups(n, d)  % split 1..n into d consecutive groups of near-equal size
sz = floor(n / d) * ones(1, d);  sz(1:mod(n, d)) = sz(1:mod(n, d)) + 1;
e = cumsum(sz);  b = [1, e(1:end-1) + 1];  g = arrayfun(@(i) b(i):e(i), 1:d, 'UniformOutput', false);
end
