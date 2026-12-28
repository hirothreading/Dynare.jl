% The data of the fs2000 cases, as tests/analytic_derivatives/fs2000_analytic_derivation.mod and fs2000_analytic_derivation_newrat.mod of Dynare 7.2's
% test suite make them: 500 (1000) periods of stoch_simul, plus measurement errors drawn from M_.H. Run through run_matlab.sh, on the
% stock Dynare 7.2 files, before make_fixtures.m. Output (OUT_DIR): fs2000_data.csv, fs2000_newrat_data.csv, and fs2000_missing_data.csv: the first
% 150 periods of fs2000_data.csv without gp_obs in the periods 1, 10 to 14 and 60, without gy_obs in 12, 40 and 60.
use_stock_dynare72();
outdir = getenv('OUT_DIR');
cases = {'fs2000_data', '0.02', '0.02', 500; 'fs2000_newrat_data', '0.014', '0.005', 1000};
for k = 1:size(cases, 1)
    [name, sa, sm, periods] = cases{k, :};
    fid = fopen([name '_simul.mod'], 'w');
    fprintf(fid, '@#define STDERR_A = %s\n@#define STDERR_M = %s\n@#include "fs2000_common.inc"\n', sa, sm);
    fprintf(fid, 'stoch_simul(order=1, periods=%d, irf=0, nomoments, noprint);\n', periods);
    fclose(fid);
    fx('clear');
    dynare([name '_simul'], 'noclearall', 'nolog', 'nograph');
    observed = @(v) oo_.endo_simul(strcmp(v, M_.endo_names), :)';
    y = [observed('gp_obs') observed('gy_obs')];
    y = y + (chol(M_.H, 'lower')*randn(2, size(y, 1)))';
    write(fullfile(outdir, [name '.csv']), y);
    if k == 1
        y = y(1:150, :);
        y([1 10:14 60], 1) = NaN;
        y([12 40 60], 2) = NaN;
        write(fullfile(outdir, 'fs2000_missing_data.csv'), y);
    end
end
fprintf('make_data: done\n');

function write(file, y)
fid = fopen(file, 'w');
fprintf(fid, 'gp_obs,gy_obs\n');
for t = 1:size(y, 1), fprintf(fid, '%s\n', strjoin(arrayfun(@(v) sprintf('%.17g', v), y(t, :), 'UniformOutput', false), ',')); end
fclose(fid);
end
