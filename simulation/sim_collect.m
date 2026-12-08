function sim_collect(outdir, csvfile)
%SIM_COLLECT  Summarise simulation results: one row per (setting, method) with, for each direction k,
%   the mean angle of a_k and its Monte Carlo standard error, the mean over k with its standard error
%   (se of the per-replicate mean over k), the number of replicates, the median run time, and at the end
%   of the row the mean angle of b_k with its standard error.
if nargin < 2, csvfile = fullfile(outdir, 'sim_summary.csv'); end
F = dir(fullfile(outdir, 'sim_set*_chunk*.mat'));
RES = [];  sets = [];
for i = 1:numel(F)
    L = load(fullfile(outdir, F(i).name));
    si = sscanf(F(i).name, 'sim_set%d');
    for j = 1:numel(L.res), L.res(j).set = si; end
    RES = [RES, L.res]; %#ok<AGROW>
    sets(si).s = L.setting; %#ok<AGROW>
end
fid = fopen(csvfile, 'w');
fprintf(fid, 'set,p,n,K0,cont,h,method,R,meanA,seA,meanB,seB');
for k = 1:5, fprintf(fid, ',a%d,se_a%d', k, k); end
fprintf(fid, ',time_median,n_FMCD_start');
for k = 1:5, fprintf(fid, ',b%d,se_b%d', k, k); end
fprintf(fid, '\n');
for si = unique([RES.set])
    s = sets(si).s;  rows = RES([RES.set] == si);
    for m = unique({rows.method}, 'stable')
        rr = rows(strcmp({rows.method}, m{1}));  R = numel(rr);
        Aang = vertcat(rr.angA);  Bang = vertcat(rr.angB);
        ma = mean(Aang, 2);  mb = mean(Bang, 2);
        fprintf(fid, '%d,%d,%d,%d,%s,%.2f,%s,%d,%.2f,%.2f,%.2f,%.2f', si, s.p, s.n, s.K0, s.cont, s.h, m{1}, R, ...
                mean(ma), std(ma) / sqrt(R), mean(mb), std(mb) / sqrt(R));
        for k = 1:5
            if k <= size(Aang, 2), fprintf(fid, ',%.2f,%.2f', mean(Aang(:, k)), std(Aang(:, k)) / sqrt(R));
            else, fprintf(fid, ',,'); end
        end
        tt = [rr.time];  tt = tt(isfinite(tt));  if isempty(tt), tt = NaN; end
        fprintf(fid, ',%.3f,%d', median(tt), sum(strcmp({rr.start}, 'FMCD')));
        for k = 1:5
            if k <= size(Bang, 2), fprintf(fid, ',%.2f,%.2f', mean(Bang(:, k)), std(Bang(:, k)) / sqrt(R));
            else, fprintf(fid, ',,'); end
        end
        fprintf(fid, '\n');
    end
end
fclose(fid);  fprintf('wrote %s\n', csvfile);
end
