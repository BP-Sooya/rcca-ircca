function [X, Y, clean] = gen_data(s, seed)
%GEN_DATA  One replicate of the simulation design s (see expA_settings).
rs = RandStream('mt19937ar', 'Seed', seed);
p = s.p;  q = s.p;  n = s.n;
psi = zeros(p, 1);  pv = [0.9 0.8 0.7 0.6 0.5];  psi(1:s.K0) = pv(1:s.K0);
% z = [zx zy] with Cov = [I diag(psi); diag(psi) I]
zx = randn(rs, n, p);
zy = zx .* psi' + randn(rs, n, q) .* sqrt(1 - psi'.^2);   % Cov(zx,zy) = diag(psi), Var(zy) = I
ex = sqrt(0.75) * randn(rs, n, p);  ey = sqrt(0.75) * randn(rs, n, q);
nc = round(s.h * n);  bad = false(n, 1);  bad(randperm(rs, n, nc)) = true;
switch s.cont
    case 'pm'
        ex(bad, :) = 6.5 + sqrt(0.07) * randn(rs, nc, p);
        ey(bad, :) = 6.5 + sqrt(0.07) * randn(rs, nc, q);
    case 'ht'
        ex(bad, :) = abs(sqrt(20) * randn(rs, nc, p));
        ey(bad, :) = abs(sqrt(20) * randn(rs, nc, q));
    case 'lev'
        ex(bad, :) = 6.5 + sqrt(0.07) * randn(rs, nc, p);
end
X = zx + ex;  Y = zy + ey;  clean = ~bad;
end
