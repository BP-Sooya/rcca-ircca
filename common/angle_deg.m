function th = angle_deg(U, V, M)
%ANGLE_DEG  Angle (degrees, in [0,90]) between corresponding columns of U and V;
%   with M, in the metric M (angle between canonical variates when M is a scatter block).
if nargin < 3 || isempty(M), M = eye(size(U, 1)); end
num = abs(sum(U .* (M * V), 1));
den = sqrt(sum(U .* (M * U), 1) .* sum(V .* (M * V), 1));
th = acosd(min(max(num ./ den, 0), 1));
end
