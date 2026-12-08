function sim_start_cov(si, reps, fn)
%SIM_START_COV  RCCA from the S start and from the non-robust start (sample mean and covariance)
%   on the same replicates of simulation setting si (added 2026-12-08).  Saves fn with res as sim_start_cmp.
here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..', 'common'));
if exist(fn, 'file'), return; end
T = sim_settings();  s = T(si);  p = s.p;  K = s.K0;  E = eye(p);  E = E(:, 1:K);
alpha = alpha_ess(2 * p, 0.90);
res = struct('rep', {}, 'method', {}, 'angA', {}, 'angB', {}, 'iters', {});
for r = reps
    [X, Y, clean] = gen_data(s, 1e6 * si + r);  Z = [X Y];
    add = @(m, A, B, it) struct('rep', r, 'method', m, 'angA', angle_deg(A, E), 'angB', angle_deg(B, E), 'iters', it);
    [~, A, B] = cca_from_scatter(cov(Z(clean, :), 1), p, K);  res(end+1) = add('Oracle', A, B, NaN); %#ok<AGROW>
    [~, A, B] = cca_from_scatter(cov(Z, 1), p, K);  res(end+1) = add('CCA', A, B, NaN); %#ok<AGROW>
    o = r_fit(Z, p, K, {'S'});
    for t = 1:2, if all(isfinite(o.S.Sigma(:))), break; end, o = r_fit(Z, p, K, {'S'}); end
    [~, A, B] = cca_from_scatter(o.S.Sigma, p, K);  res(end+1) = add('S', A, B, NaN); %#ok<AGROW>
    M0 = {o.S.mu, mean(Z, 1)};  S0 = {o.S.Sigma, cov(Z, 1)};  st = {'S', 'Cov'};
    for j = 1:2
        Rc = rcca_fit(Z, p, alpha, M0{j}, S0{j}, K);
        res(end+1) = add(['RCCA-' st{j}], Rc.A, Rc.B, Rc.iters); %#ok<AGROW>
    end
end
setting = s;  save(fn, 'setting', 'res', '-v7');
end
