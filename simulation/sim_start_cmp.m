function sim_start_cmp(si, reps, fn)
%SIM_START_CMP  RCCA and IRCCA from the S start and from the reweighted FMCD start on the same replicates
%   of simulation setting si (paired comparison of the two starts, added 2026-12-03).  Saves fn with res as sim_run.
here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..', 'common'));
if exist(fn, 'file'), return; end
T = sim_settings();  s = T(si);  p = s.p;  K = s.K0;  E = eye(p);  E = E(:, 1:K);
alpha = alpha_ess(2 * p, 0.90);  tau = 0.22;
res = struct('rep', {}, 'method', {}, 'angA', {}, 'angB', {}, 'time', {}, 'iters', {}, 'start', {});
for r = reps
    [X, Y, clean] = gen_data(s, 1e6 * si + r);  Z = [X Y];
    add = @(m, A, B, t, it) struct('rep', r, 'method', m, 'angA', angle_deg(A, E), ...
                                  'angB', angle_deg(B, E), 'time', t, 'iters', it, 'start', '');
    [~, A, B] = cca_from_scatter(cov(Z(clean, :), 1), p, K);  res(end+1) = add('Oracle', A, B, NaN, NaN); %#ok<AGROW>
    tic;  [muF, SF] = fmcd_scatter(Z, r);  tF = toc;
    [~, A, B] = cca_from_scatter(SF, p, K);  res(end+1) = add('FMCD', A, B, tF, NaN); %#ok<AGROW>
    o = r_fit(Z, p, K, {'S'});
    for t = 1:2, if all(isfinite(o.S.Sigma(:))), break; end, o = r_fit(Z, p, K, {'S'}); end
    [~, A, B] = cca_from_scatter(o.S.Sigma, p, K);  res(end+1) = add('S', A, B, o.S.time, NaN); %#ok<AGROW>
    st = {'S', 'FMCD'};  M0 = {o.S.mu, muF};  S0 = {o.S.Sigma, SF};
    for j = 1:2
        tic;  Rc = rcca_fit(Z, p, alpha, M0{j}, S0{j}, K);  t = toc;
        if ~Rc.ok, continue; end
        res(end+1) = add(['RCCA-' st{j}], Rc.A, Rc.B, t, Rc.iters); %#ok<AGROW>
        Sc = Rc.Scorr;  tic;
        [Ai, Bi, ~, info] = ircca_v2(X - Rc.mu(1:p), Y - Rc.mu(p+1:end), Sc(1:p, 1:p), ...
                                     Sc(p+1:end, p+1:end), tau, Rc.A, Rc.B);
        res(end+1) = add(['IRCCA-' st{j}], Ai, Bi, toc, sum(info.niter)); %#ok<AGROW>
    end
end
setting = s;  save(fn, 'setting', 'res', '-v7');
end
