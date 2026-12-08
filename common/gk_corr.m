function r = gk_corr(s, t)
%GK_CORR  Gnanadesikan-Kettenring robust correlation using the MAD.
%   s, t: canonical variates X*a_k and Y*b_k.  Scale constants cancel, so the
%   estimate is consistent for the canonical correlation under elliptical models.
s = s / mad(s, 1);  t = t / mad(t, 1);
sp = mad(s + t, 1)^2;  sm = mad(s - t, 1)^2;
r = (sp - sm) / (sp + sm);
end
