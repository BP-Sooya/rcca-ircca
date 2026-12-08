function T = expA_settings()
%EXPA_SETTINGS  Simulation grid for the dimension / sample-size study.
%   Base design of the paper (Sec. 6.2): z ~ N(0,[I Psi; Psi I]), x,y = z + e, e ~ N(0, 0.75 I),
%   Psi = diag(psi_1..psi_K0, 0, ...), psi = (0.9 0.8 0.7 0.6 0.5).
%   cont: 'none' | 'pm' (point mass, both views) | 'ht' (asymmetric high-variance contamination |N(0,20)|, both views; called heavy tail in early notes)
%         | 'lev' (point mass in the X view only: bad leverage in one view)
%   Row = one setting; R replicates each, run in chunks (see expA_run).
T = struct('p', {}, 'n', {}, 'K0', {}, 'cont', {}, 'h', {});
for p = [10 50]   % p = 100 dropped (author 2026-11-30): Rocke S and MM fail for p+q >= 100
    % n/(p+q) >= 10: for p = q = 100 and n = 500 the S estimator (the RCCA start) fails and even the
    % oracle is at about 80 degrees, so larger n are used for p = 50, 100.
    if p == 10, nn = [500 2000 5000]; else, nn = [2000 5000 20000]; end
    for n = nn
        T(end+1) = struct('p', p, 'n', n, 'K0', 5, 'cont', 'none', 'h', 0); %#ok<AGROW>
        for c = {'pm', 'ht', 'lev'}
            T(end+1) = struct('p', p, 'n', n, 'K0', 5, 'cont', c{1}, 'h', 0.10); %#ok<AGROW>
        end
    end
end
% fewer non-zero canonical correlations (K0 = 2), n = 2000
for p = [10 50]
    for c = {'none', 'pm', 'ht', 'lev'}
        h = 0.10 * ~strcmp(c{1}, 'none');
        T(end+1) = struct('p', p, 'n', 2000, 'K0', 2, 'cont', c{1}, 'h', h); %#ok<AGROW>
    end
end
% p = q = 20 (p+q = 40), changed from 25 by the author 2026-12-02 (was added 2026-11-30): the largest dimension at which the Rocke S
% start and all competitors (S, MM) still run. Appended at the end so settings 1-32 keep their numbers.
for c = {'none', 'pm', 'ht', 'lev'}
    h = 0.10 * ~strcmp(c{1}, 'none');
    T(end+1) = struct('p', 20, 'n', 2000, 'K0', 5, 'cont', c{1}, 'h', h); %#ok<AGROW>
end
T(end+1) = struct('p', 20, 'n', 5000, 'K0', 5, 'cont', 'pm', 'h', 0.10);
% contamination-level grid of the main design, p = q = 10, n = 2000, for the main-text figure of the angle
% against h (added 2026-12-03, settings 38-43; h = 0 and 0.10 are settings 5-7).
for c = {'pm', 'ht'}
    for h = [0.05 0.15 0.20]
        T(end+1) = struct('p', 10, 'n', 2000, 'K0', 5, 'cont', c{1}, 'h', h); %#ok<AGROW>
    end
end
end
