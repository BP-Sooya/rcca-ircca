function [mu, S] = fmcd_scatter(Z, seed)
%FMCD_SCATTER  Reweighted FAST-MCD location/scatter with h = ceil((n+d+1)/2)  (MATLAB robustcov,
%   Statistics and Machine Learning Toolbox).  In GNU Octave, the statistics package provides robustcov.
if nargin > 1, rng(seed); end
[S, mu] = robustcov(Z, 'Method', 'fmcd', 'OutlierFraction', 0.5);
mu = mu(:)';  S = (S + S') / 2;
end
