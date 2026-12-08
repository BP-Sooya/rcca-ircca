function a = alpha_ess(m, target)
%ALPHA_ESS  alpha such that the Gaussian effective sample size of the RCCA weights is target*n:
%   ESS(alpha) = (1+2c)^{m/2} / (1+c)^m,  c = (1-alpha)/alpha,  m = p+q  (eq. ess of the paper).
if nargin < 2, target = 0.90; end
f = @(a) (1 + 2*(1-a)./a).^(m/2) ./ (1 + (1-a)./a).^m - target;
a = fzero(f, [0.3, 1 - 1e-9]);
end
