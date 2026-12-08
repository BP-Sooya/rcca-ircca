function out = r_fit(Z, p, K, methods)
%R_FIT  Fit S (Rocke), MM (rrcov) and/or projection-pursuit CCA (ccaPP) by calling R.
%   methods: cell array from {'S','MM','ccaS','ccaM'}.  Requires Rscript on the PATH
%   and the R packages rrcov and ccaPP.
%   out.(m).time (seconds, inside R), and out.S.mu / out.S.Sigma, out.ccaS.A / .B / .rho, ...
%   Fields are NaN if the R fit failed.
[n, d] = size(Z);  q = d - p;
here = fileparts(mfilename('fullpath'));
rscript = fullfile(here, '..', 'r', 'fit_R.R');
fi = [tempname '.bin'];  fo = [tempname '.bin'];
fid = fopen(fi, 'w');  fwrite(fid, Z', 'double');  fclose(fid);       % row-major
cmd = sprintf('"%s" "%s" "%s" %d %d %d %d %s "%s"', find_rscript(), rscript, fi, n, d, p, K, strjoin(methods, ','), fo);
[st, msg] = system(cmd);
delete(fi);
if st ~= 0, error('r_fit:R', 'Rscript failed:\n%s', msg); end
fid = fopen(fo, 'r');  v = fread(fid, inf, 'double');  fclose(fid);  delete(fo);
pos = 0;  out = struct;
for i = 1:numel(methods)
    m = methods{i};  o.time = v(pos + 1);  pos = pos + 1;
    if any(strcmp(m, {'S', 'MM'}))
        o2 = struct('time', o.time, 'mu', v(pos + (1:d))', 'Sigma', reshape(v(pos + d + (1:d*d)), d, d));
        o2.Sigma = (o2.Sigma + o2.Sigma') / 2;  pos = pos + d + d * d;
    else
        o2 = struct('time', o.time, 'A', reshape(v(pos + (1:p*K)), p, K), ...
                    'B', reshape(v(pos + p*K + (1:q*K)), q, K), 'rho', v(pos + p*K + q*K + (1:K)));
        pos = pos + p*K + q*K + K;
    end
    out.(m) = o2;
end
end

function r = find_rscript()
%FIND_RSCRIPT  Rscript on the PATH, else the usual install locations (MATLAB started from the macOS
%   Dock does not see the shell PATH).  Set the environment variable RSCRIPT to override.
r = getenv('RSCRIPT');  if ~isempty(r), return; end
[st, o] = system('command -v Rscript');  if st == 0 && ~isempty(strtrim(o)), r = strtrim(o); return; end
c = {'/usr/local/bin/Rscript', '/opt/homebrew/bin/Rscript', ...
     '/Library/Frameworks/R.framework/Resources/bin/Rscript', '/usr/bin/Rscript', ...
     'C:\Program Files\R\R-4.4.0\bin\Rscript.exe'};
for i = 1:numel(c), if exist(c{i}, 'file'), r = c{i}; return; end, end
error('r_fit:noR', ['Rscript not found. Install R (cran.r-project.org) and the package rrcov, or set ' ...
      'setenv(''RSCRIPT'', ''/path/to/Rscript''), or use opts.start = ''FMCD''.']);
end
