% The data of the DSGE-VAR parity test (README.md). Run it through run_matlab.sh make_inputs. Uses MATLAB Dynare 7.2 routines only.
% - datarabanal_hybrid.csv: by simul_hybrid.mod, the first of the three files of Dynare's test suite: the observed variables of its datarabanal_hybrid.m;
% - growth_data.csv: the last 100 of 200 periods simulated at order 1 from growth.mod.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
outdir = getenv('OUT_DIR');
global oo_ M_
dynare('simul_hybrid', 'noclearall', 'nograph');
run('datarabanal_hybrid.m');     % the vectors, with the 8 digits of datatomfile
fid = fopen(fullfile(outdir, 'datarabanal_hybrid.csv'), 'w');
fprintf(fid, 'pie,r,rw,y\n');
fprintf(fid, '%.8g,%.8g,%.8g,%.8g\n', [pie(:) r(:) rw(:) y(:)]');
fclose(fid);
fx('clear');
src = fileread('growth.mod');
k = regexp(src, '(?m)^estimated_params;', 'once');
fid = fopen('growth_simul.mod', 'w');
fwrite(fid, [src(1:k-1) sprintf('stoch_simul(order=1, periods=200, irf=0, noprint);\n')]);
fclose(fid);
dynare('growth_simul', 'noclearall', 'nograph');
y = oo_.endo_simul(strcmp(M_.endo_names, 'y'), end-99:end);
c = oo_.endo_simul(strcmp(M_.endo_names, 'c'), end-99:end);
fid = fopen(fullfile(outdir, 'growth_data.csv'), 'w');
fprintf(fid, 'y,c\n');
fprintf(fid, '%.10g,%.10g\n', [y; c]);
fclose(fid);
fprintf('make_inputs: done\n');
