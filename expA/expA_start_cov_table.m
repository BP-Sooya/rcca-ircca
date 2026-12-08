function expA_start_cov_table(dirin, fnout)
%EXPA_START_COV_TABLE  Summary of expA_start_cov (SM11.2): mean angle of ahat_k over k and replicates,
%   its standard error, and the number of replicates more than 20 degrees above the oracle.
ms = {'Oracle', 'CCA', 'S', 'RCCA-S', 'RCCA-Cov'};
fid = fopen(fnout, 'w');
fprintf(fid, 'h,method,mean_angle,se,n_above_oracle_20,n_same_as_RCCA-S_1deg\n');
for si = [5 38 6 39 40]
    L = load(fullfile(dirin, sprintf('startcov_s%02d.mat', si)));  res = L.res;
    R = max([res.rep]);  m = nan(R, numel(ms));
    for i = 1:numel(res)
        j = find(strcmp(res(i).method, ms));  m(res(i).rep, j) = mean(res(i).angA);
    end
    for j = 1:numel(ms)
        fprintf(fid, '%.2f,%s,%.2f,%.2f,%d,%d\n', L.setting.h, ms{j}, mean(m(:, j)), std(m(:, j)) / sqrt(R), ...
                sum(m(:, j) - m(:, 1) > 20), sum(abs(m(:, j) - m(:, 4)) < 1));
    end
end
fclose(fid);
end
