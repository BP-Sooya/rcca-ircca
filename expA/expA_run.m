function expA_run(task, outdir, R, chunk, opts)
%EXPA_RUN  One SLURM array task of the dimension / sample-size study.
%   task  : 1-based array index; setting = ceil(task / (R/chunk)), replicates chunk-by-chunk.
%   outdir: folder for the result files (one .mat per task).
%   R     : replicates per setting (default 100); chunk: replicates per task (default 10).
%   opts.ccapp_maxp: run ccaPP only if p <= this (default 50; ccaPP is very slow for p = 100).
%   opts.ccapp_maxn: ... and only if n <= this (default 5000).
%   opts.rar_maxp  : run RAR-LTS only if p <= this (default 100).
%   Methods: CCA, Oracle (CCA on clean obs.), FMCD, S, MM, ccaPP-S, ccaPP-M, RAR-LTS, RCCA, IRCCA.
%   RCCA: alpha = alpha_ess(p+q, 0.90), start = S estimate; IRCCA: tau = 0.22, scatter blocks and
%   initial pairs from RCCA (corrected scatter), as in the paper.
%   Saved per replicate: angles (degrees) between a_k (b_k) and e_k, k = 1..K0, and run times.
if nargin < 3 || isempty(R), R = 100; end
if nargin < 4 || isempty(chunk), chunk = 10; end
if nargin < 5, opts = struct; end
if ~isfield(opts, 'ccapp_maxp'), opts.ccapp_maxp = 50; end
if ~isfield(opts, 'ccapp_maxn'), opts.ccapp_maxn = 5000; end
if ~isfield(opts, 'rar_maxp'), opts.rar_maxp = 100; end
if ischar(task), task = str2double(task); end
here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..', 'common'));
T = expA_settings();  per = R / chunk;
si = ceil(task / per);  ci = task - (si - 1) * per;
if si > numel(T), fprintf('task %d: nothing to do\n', task); return; end
s = T(si);  reps = (ci - 1) * chunk + (1:chunk);
fn = fullfile(outdir, sprintf('expA_set%03d_chunk%02d.mat', si, ci));
if exist(fn, 'file'), fprintf('%s exists, skipping\n', fn); return; end
if ~exist(outdir, 'dir'), mkdir(outdir); end
p = s.p;  q = s.p;  K = s.K0;  E = eye(p);  E = E(:, 1:K);
alpha = alpha_ess(p + q, 0.90);  tau = 0.22;
Rmeth = {'S', 'MM'};
if p <= opts.ccapp_maxp && s.n <= opts.ccapp_maxn, Rmeth = [Rmeth, {'ccaS', 'ccaM'}]; end
res = struct('rep', {}, 'method', {}, 'angA', {}, 'angB', {}, 'time', {}, 'iters', {}, 'start', {});
fprintf('setting %d: p=q=%d n=%d K0=%d cont=%s h=%.2f, alpha=%.4f, reps %d-%d\n', ...
        si, p, s.n, K, s.cont, s.h, alpha, reps(1), reps(end));
for r = reps
    [X, Y, clean] = gen_data(s, 1e6 * si + r);  Z = [X Y];
    add = @(m, A, B, t, it) struct('rep', r, 'method', m, 'angA', angle_deg(A, E), ...
                                  'angB', angle_deg(B, E), 'time', t, 'iters', it, 'start', '');
    tic;  [~, A, B] = cca_from_scatter(cov(Z, 1), p, K);  res(end+1) = add('CCA', A, B, toc, NaN); %#ok<AGROW>
    [~, A, B] = cca_from_scatter(cov(Z(clean, :), 1), p, K);  res(end+1) = add('Oracle', A, B, NaN, NaN); %#ok<AGROW>
    try
        clear SF muF;  tic;  [muF, SF] = fmcd_scatter(Z, r);  t = toc;
        [~, A, B] = cca_from_scatter(SF, p, K);  res(end+1) = add('FMCD', A, B, t, NaN); %#ok<AGROW>
    catch err, warning('FMCD failed: %s', err.message); end
    o = r_fit(Z, p, K, Rmeth);
    for m = {'S', 'MM'}
        if all(isfinite(o.(m{1}).Sigma(:)))
            [~, A, B] = cca_from_scatter(o.(m{1}).Sigma, p, K);  res(end+1) = add(m{1}, A, B, o.(m{1}).time, NaN); %#ok<AGROW>
        end
    end
    for m = {'ccaS', 'ccaM'}
        if isfield(o, m{1}) && all(isfinite(o.(m{1}).A(:)))
            nm = strrep(strrep(m{1}, 'ccaS', 'ccaPP-S'), 'ccaM', 'ccaPP-M');
            res(end+1) = add(nm, o.(m{1}).A, o.(m{1}).B, o.(m{1}).time, NaN); %#ok<AGROW>
        end
    end
    if p <= opts.rar_maxp
        tic;  [A, B] = rar_lts(X, Y, K, 0.75, 50, 1e-4, r);  res(end+1) = add('RAR-LTS', A, B, toc, NaN); %#ok<AGROW>
    end
    % RCCA start: Rocke S as in the paper; if rrcov's Rocke S fails (it does for p+q >= 100),
    % fall back to the FMCD estimate (decision 2026-11-30, recommended option; recorded in 'start').
    start = 'S';  mu0 = o.S.mu;  S0 = o.S.Sigma;  t0 = o.S.time;
    if ~all(isfinite(S0(:))) && exist('SF', 'var') && all(isfinite(SF(:)))
        start = 'FMCD';  mu0 = muF;  S0 = SF;  t0 = NaN;
    end
    if all(isfinite(S0(:)))
        tic;  Rc = rcca_fit(Z, p, alpha, mu0, S0, K);  t = toc;
        if Rc.ok
            res(end+1) = add('RCCA', Rc.A, Rc.B, t + t0, Rc.iters); %#ok<AGROW>
            res(end).start = start;
            Sc = Rc.Scorr;  tic;
            [Ai, Bi, ~, info] = ircca_v2(X - Rc.mu(1:p), Y - Rc.mu(p+1:end), Sc(1:p, 1:p), ...
                                         Sc(p+1:end, p+1:end), tau, Rc.A, Rc.B);
            res(end+1) = add('IRCCA', Ai, Bi, toc, sum(info.niter)); %#ok<AGROW>
            res(end).start = start;
        else
            warning('RCCA did not converge (rep %d)', r);
        end
    end
    fprintf('  rep %d done\n', r);
end
setting = s;  save(fn, 'setting', 'res', 'alpha', 'tau', '-v7');
end
