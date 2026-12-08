function sim_alpha_tau(si, reps, fn)
%SIM_ALPHA_TAU  Other tuning choices on the same replicates of simulation setting si (section SM sim-alt): RCCA and
%   IRCCA with alpha from eq. (ess) at a 90% (default) and a 95% effective sample size, both from the S
%   start, and IRCCA with tau = 0.1 instead of 0.22 from the default RCCA.  Saves fn with res as sim_run.
%   Methods: RCCA, IRCCA (defaults), RCCA-ESS95, IRCCA-ESS95, IRCCA-tau0.1, and the oracle.
here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..', 'common'));
if exist(fn, 'file'), return; end
T = sim_settings();  s = T(si);  p = s.p;  K = s.K0;  E = eye(p);  E = E(:, 1:K);
al = [alpha_ess(2 * p, 0.90), alpha_ess(2 * p, 0.95)];  nm = {'', '-ESS95'};
res = struct('rep', {}, 'method', {}, 'angA', {}, 'angB', {}, 'time', {}, 'iters', {}, 'start', {});
for r = reps
    [X, Y, clean] = gen_data(s, 1e6 * si + r);  Z = [X Y];
    add = @(m, A, B, t, it) struct('rep', r, 'method', m, 'angA', angle_deg(A, E), ...
                                  'angB', angle_deg(B, E), 'time', t, 'iters', it, 'start', 'S');
    [~, A, B] = cca_from_scatter(cov(Z(clean, :), 1), p, K);  res(end+1) = add('Oracle', A, B, NaN, NaN); %#ok<AGROW>
    o = r_fit(Z, p, K, {'S'});
    for t = 1:2, if all(isfinite(o.S.Sigma(:))), break; end, o = r_fit(Z, p, K, {'S'}); end
    if ~all(isfinite(o.S.Sigma(:))), continue; end
    for j = 1:2
        tic;  Rc = rcca_fit(Z, p, al(j), o.S.mu, o.S.Sigma, K);  t = toc;
        if ~Rc.ok, continue; end
        res(end+1) = add(['RCCA' nm{j}], Rc.A, Rc.B, t, Rc.iters); %#ok<AGROW>
        Sc = Rc.Scorr;  taus = 0.22;  if j == 1, taus = [0.22 0.1]; end
        for tau = taus
            tic;
            [Ai, Bi, ~, info] = ircca_v2(X - Rc.mu(1:p), Y - Rc.mu(p+1:end), Sc(1:p, 1:p), ...
                                         Sc(p+1:end, p+1:end), tau, Rc.A, Rc.B);
            m = ['IRCCA' nm{j}];  if tau ~= 0.22, m = sprintf('IRCCA-tau%g', tau); end
            res(end+1) = add(m, Ai, Bi, toc, sum(info.niter)); %#ok<AGROW>
        end
    end
end
setting = s;  alpha = al;  save(fn, 'setting', 'res', 'alpha', '-v7');
end
