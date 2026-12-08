function [A, B, rho, info] = ircca(X, Y, K, opts)
%IRCCA  Robust CCA by sequential minimisation of a bounded loss of the residuals (Section 3.2,
%   Algorithm 3.1: exact block majorization-minimization).
%
%   [A, B, rho] = ircca(X, Y, K)
%   [A, B, rho, info] = ircca(X, Y, K, opts)
%
%   X (n x p), Y (n x q): paired observations (rows).  K: number of canonical pairs.
%   The k-th pair minimises  sum_i l_tau((x_i'a - y_i'b)/sigma_k),  l_tau(v) = {1 - exp(-tau v^2/2)}/tau,
%   subject to a'Sxx a = b'Syy b = 1 and a'Sxx a_l = b'Syy b_l = 0 for l < k, where Sxx and Syy
%   are robust within-view scatter matrices (ANY robust estimator can be used).  sigma_k is
%   1.4826 * MAD of the initial residuals, fixed during the iterations.
%   A (p x K), B (q x K): canonical directions; rho (K x 1): Gnanadesikan-Kettenring correlations
%   of the canonical variates with the MAD.
%
%   opts (all optional):
%     .tau       robustness parameter (default 0.22, asymptotic efficiency 0.95; Section 5.2)
%     .mu        location used to centre the data          } default: all three from RCCA,
%     .Sxx, .Syy robust scatter blocks for the constraints } [A0,B0,~,o] = rcca(X,Y,K),
%     .A0, .B0   initial pairs (p x K, q x K)              } mu = o.mu, Sxx/Syy = blocks of o.Sigma
%     .rcca      options passed to RCCA when it supplies the defaults
%     .maxit, .tol  inner MM iterations per pair (defaults 500, 1e-10)
%   info: .sigma (residual scales), .niter (MM iterations per pair), .obj (objective histories,
%         monotonically decreasing, Theorem 3.6).
%
%   Example: see demo_rcca_ircca.m.   See also RCCA.
here = fileparts(mfilename('fullpath'));  if exist(fullfile(here, 'common'), 'dir'), addpath(fullfile(here, 'common')); end
if nargin < 4, opts = struct; end
p = size(X, 2);
if ~isfield(opts, 'tau'), opts.tau = 0.22; end
need = ~isfield(opts, 'Sxx') || ~isfield(opts, 'Syy') || ~isfield(opts, 'A0') || ~isfield(opts, 'B0') || ~isfield(opts, 'mu');
if need
    ro = struct;  if isfield(opts, 'rcca'), ro = opts.rcca; end
    [A0, B0, ~, o] = rcca(X, Y, K, ro);
    if ~isfield(opts, 'mu'),  opts.mu = o.mu; end
    if ~isfield(opts, 'Sxx'), opts.Sxx = o.Sigma(1:p, 1:p); end
    if ~isfield(opts, 'Syy'), opts.Syy = o.Sigma(p+1:end, p+1:end); end
    if ~isfield(opts, 'A0'),  opts.A0 = A0; end
    if ~isfield(opts, 'B0'),  opts.B0 = B0; end
end
io = struct;  if isfield(opts, 'maxit'), io.maxit = opts.maxit; end;  if isfield(opts, 'tol'), io.tol = opts.tol; end
mu = opts.mu(:)';
[A, B, rho, info] = ircca_v2(X - mu(1:p), Y - mu(p+1:end), opts.Sxx, opts.Syy, opts.tau, ...
                             opts.A0(:, 1:K), opts.B0(:, 1:K), io);
end
