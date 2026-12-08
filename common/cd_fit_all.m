function [est, ex] = cd_fit_all(Zf, Zs, p, K, alpha, tau, seed, rar_maxp, do_ccapp)
%CD_FIT_ALL  Fit all change-detection methods of the paper (section 6.2.1) to Z = [X Y].
%   Zf: pixels used for CCA, IR-MAD and RCCA/IRCCA (at most 300000); Zs: the 20000-pixel subsample used
%   for FMCD, S, MM and RAR-LTS and for the S start of RCCA.  Returns est{j} = {mu, A, B, robust} for
%   methods {'CCA','IR-MAD','FMCD','S','MM','RAR-LTS','RCCA','IRCCA','ccaPP-S','ccaPP-M'} (empty if a
%   method failed or was skipped; ccaPP only if do_ccapp, default true, fitted on Zs like FMCD/S/MM); robust = true means the MAD variates are scaled by 1.4826*MAD, else by the SD.
%   ex (optional): the starts ex.S = {mu, Sigma} (Rocke S) and ex.F = {mu, Sigma} (FMCD), empty if failed,
%   and ex.time, the computing time in seconds of each method (RCCA: Algorithm 1 only, without the start).
%   Used by expC_b0 (tables of the paper).
if nargin < 8 || isempty(rar_maxp), rar_maxp = 10; end
if nargin < 9 || isempty(do_ccapp), do_ccapp = true; end
est = cell(1, 10);  ex = struct('S', {{}}, 'F', {{}}, 'time', nan(1, 10));
t0 = tic;  [~, A, Bv] = cca_from_scatter(cov(Zf, 1), p, K);  est{1} = {mean(Zf), A, Bv, false};  ex.time(1) = toc(t0);
t0 = tic;  [mu, A, Bv] = irmad_fit(Zf, p, K);  est{2} = {mu, A, Bv, false};  ex.time(2) = toc(t0);
t0 = tic;
try, [muF, SF] = fmcd_scatter(Zs, seed + 1);  [~, A, Bv] = cca_from_scatter(SF, p, K);  est{3} = {muF, A, Bv, true};  ex.F = {muF, SF}; catch, end
ex.time(3) = toc(t0);
rm = {'S', 'MM'};  if do_ccapp, rm = [rm, {'ccaS', 'ccaM'}]; end
o = r_fit(Zs, p, K, rm);
tcol = [4 5 9 10];   % columns of S, MM, ccaPP-S, ccaPP-M (time inside R)
for j = 1:numel(rm), if isfield(o.(rm{j}), 'time'), ex.time(tcol(j)) = o.(rm{j}).time; end, end
if all(isfinite(o.S.Sigma(:))),  [~, A, Bv] = cca_from_scatter(o.S.Sigma, p, K);  est{4} = {o.S.mu, A, Bv, true};  ex.S = {o.S.mu, o.S.Sigma}; end
if all(isfinite(o.MM.Sigma(:))), [~, A, Bv] = cca_from_scatter(o.MM.Sigma, p, K); est{5} = {o.MM.mu, A, Bv, true}; end
if p <= rar_maxp
    t0 = tic;  [A, Bv] = rar_lts(Zs(:, 1:p), Zs(:, p+1:end), K, 0.75, 50, 1e-4, seed);  ex.time(6) = toc(t0);
    mu = [median(Zs(:, 1:p)) median(Zs(:, p+1:end))];  est{6} = {mu, A, Bv, true};
end
if do_ccapp   % projection pursuit gives directions only; centre with the coordinatewise median
    muP = [median(Zs(:, 1:p)) median(Zs(:, p+1:end))];
    if all(isfinite(o.ccaS.A(:))), est{9} = {muP, o.ccaS.A, o.ccaS.B, true}; end
    if all(isfinite(o.ccaM.A(:))), est{10} = {muP, o.ccaM.A, o.ccaM.B, true}; end
end
mu0 = o.S.mu;  S0 = o.S.Sigma;
if ~all(isfinite(S0(:))) && ~isempty(est{3}), mu0 = muF;  S0 = SF; end   % Rocke S failed: FMCD start
if all(isfinite(S0(:)))
    t0 = tic;  Rc = rcca_fit(Zf, p, alpha, mu0, S0, K);  ex.time(7) = toc(t0);
    if Rc.ok
        est{7} = {Rc.mu, Rc.A, Rc.B, true};  Sc = Rc.Scorr;
        t0 = tic;
        [Ai, Bi] = ircca_v2(Zf(:, 1:p) - Rc.mu(1:p), Zf(:, p+1:end) - Rc.mu(p+1:end), ...
                            Sc(1:p, 1:p), Sc(p+1:end, p+1:end), tau, Rc.A, Rc.B);
        est{8} = {Rc.mu, Ai, Bi, true};  ex.time(8) = toc(t0);
    end
end
end
