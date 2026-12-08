function R = counterexample_normalize()
%COUNTEREXAMPLE_NORMALIZE  Section SM6 (sm:counterexample): normalizing the unconstrained minimizer does
%   not solve the constrained block problem (eq:trs), and iterating that update does not minimize F_k
%   on the constraint set.  One a-update of the first pair (k = 1) with b fixed, d_x = d_y = 2, M = I.
%   (1) One block update from a0: exact minimizer of the majorizer (Lemma 3.4, solve_eq_trs) versus the
%       M-normalized unconstrained minimizer Q^{-1}c.
%   (2) Limits: exact block-MM in a versus IRLS for the unconstrained minimizer followed by
%       normalization, against the global minimizer of F_k(., b) on the circle found by a grid search.
%   Prints angles in degrees between the lines spanned by the vectors and the objective values.
here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..', 'common'));
rng(1);
n = 500;  tau = 0.3;  sig = 1;
X = randn(n, 2) .* [1 10];
Y = X * [0.2 0; 0 0.05] + randn(n, 2);
b = [1; 1] / sqrt(2);  t = Y * b;  M = eye(2);
F = @(a) mean((1 - exp(-tau / 2 * ((X * a - t) / sig).^2)) / tau);
ang = @(u, v) acosd(min(1, abs(u' * v) / (norm(u) * norm(v))));
QC = @(a) deal((X .* wts(a))' * X / (n * sig^2), (X .* wts(a))' * t / (n * sig^2));
    function w = wts(a), w = exp(-tau / 2 * ((X * a - t) / sig).^2); end
% (1) one block update
a0 = X \ t;  a0 = a0 / sqrt(a0' * M * a0);
[Q, c] = QC(a0);  G = @(a) 0.5 * a' * Q * a - c' * a;
az = solve_eq_trs(Q, c, M);
an = Q \ c;  an = an / sqrt(an' * M * an);
R.one = [ang(az, an), G(az), G(an), F(az), F(an)];
% (2) limits of the two iterations
a = a0;
for it = 1:2000
    [Q, c] = QC(a);  anew = solve_eq_trs(Q, c, M);
    if norm(anew - a) < 1e-12, a = anew; break; end
    a = anew;
end
amm = a;  itmm = it;
a = X \ t;
for it = 1:2000
    w = wts(a);  anew = (X .* w)' * X \ ((X .* w)' * t);
    if norm(anew - a) < 1e-12 * norm(a), a = anew; break; end
    a = anew;
end
airls = a / sqrt(a' * M * a);
th = linspace(0, pi, 200001);  A = [cos(th); sin(th)];
vals = mean((1 - exp(-tau / 2 * ((X * A - t) / sig).^2)) / tau, 1);
[fmin, j] = min(vals);  ag = A(:, j);
R.lim = [ang(amm, ag), ang(airls, ag), F(amm), F(airls), fmin, itmm];
fprintf('one update: angle(exact, normalized) = %.2f deg, G %.5f vs %.5f, F %.5f vs %.5f\n', R.one);
fprintf('limits: angle(block-MM, grid) = %.3f deg, angle(normalized IRLS, grid) = %.2f deg\n', R.lim(1:2));
fprintf('        F block-MM %.5f, F normalized IRLS %.5f, F grid %.5f (block-MM iterations %d)\n', R.lim(3:6));
fprintf('        |a_irls| before normalization %.3f\n', norm(a));
end
