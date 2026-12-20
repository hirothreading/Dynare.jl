% MATLAB's posterior mode of the Smets and Wouters (2007) model from the initial values of
% estimated_params, with mode_compute=4 (csminwel) or mode_compute=5 (newrat), on the default
% set-up (lik_init=1, no presample, mh_replic=0): the mode, the log posterior kernel there, the
% diagonal of the Hessian (hh of <model>/Output/<model>_mode.mat), iterations and time. Run it
% through run_matlab.sh make_mode_fixtures with MODE_COMPUTE=4 or MODE_COMPUTE=5 in the
% environment (one search per MATLAB session; APPEND=1 appends to the files of an earlier session).
% Uses MATLAB Dynare 7.2 routines only; no values are typed in here.

addpath(pwd);
outdir = getenv('OUT_DIR');
mc = str2double(getenv('MODE_COMPUTE'));
assert(ismember(mc, [4 5]), 'MODE_COMPUTE must be 4 or 5');
append = strcmp(getenv('APPEND'), '1');
global M_ options_ oo_ estim_params_ bayestopt_

txt = fileread('sw2007_default.mod');
k = strfind(txt, 'estimation(');
assert(isscalar(k));
txt = [txt(1:k-1) sprintf('estimation(datafile=''usmodel_data.csv'', mode_compute=%d, first_obs=1, mh_replic=0, plot_priors=0, nograph, nodiagnostic);\n', mc)];
name = sprintf('sw2007_mode%d', mc);
fid = fopen([name '.mod'], 'w'); fwrite(fid, txt); fclose(fid);

t0 = tic;
console = evalc("dynare(name, 'noclearall', 'nograph')");
elapsed = toc(t0);
lines = splitlines(console);
fprintf('%s\n', strjoin(lines(max(1, end-12):end), newline));

names = bayestopt_.name(:);
x = oo_.posterior.optimization.mode(:);
logpost = oo_.posterior.optimization.log_density;
info = oo_.posterior.optimization.optimization_info;
m = load(fullfile(name, 'Output', [name '_mode.mat']));
hh = m.hh;
[x0, ~] = set_prior(estim_params_, M_, options_);
[f0, i0] = eval_point(x0(:), M_, estim_params_, oo_, options_, bayestopt_);
[f1, i1, lp1] = eval_point(x, M_, estim_params_, oo_, options_, bayestopt_);
assert(i0(1) == 0 && i1(1) == 0 && abs(-f1 - logpost) <= 1e-9 * max(1, abs(logpost)));

file = fullfile(outdir, 'fixtures_mode.csv');
if append
    fid = fopen(file, 'a');
else
    fid = fopen(file, 'w');
    fprintf(fid, '# Smets and Wouters (2007): posterior mode of the default set-up (lik_init=1, no presample) from the initial values of estimated_params, MATLAB mode_compute=4 (csminwel) and 5 (newrat). Written by make_mode_fixtures.m; do not edit.\n');
    fprintf(fid, '# Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
    fprintf(fid, 'mode_compute,quantity,name,value\n');
end
for i = 1:numel(names)
    fprintf(fid, '%d,param,%s,%.17g\n', mc, names{i}, x(i));
    fprintf(fid, '%d,hessian_diag,%s,%.17g\n', mc, names{i}, hh(i, i));
end
fprintf(fid, '%d,logpost,,%.17g\n', mc, logpost);
fprintf(fid, '%d,logprior,,%.17g\n', mc, lp1);
fprintf(fid, '%d,logpost_initial_values,,%.17g\n', mc, -f0);
fprintf(fid, '%d,iterations,,%.17g\n', mc, info.iterations);
fprintf(fid, '%d,funcCount,,%.17g\n', mc, info.funcCount);
fprintf(fid, '%d,exitflag,,%.17g\n', mc, info.exitflag);
fprintf(fid, '%d,runtime_seconds,,%.17g\n', mc, info.runtime);
fprintf(fid, '%d,laplace,,%.17g\n', mc, oo_.MarginalDensity.LaplaceApproximation);
fclose(fid);

file = fullfile(outdir, 'mode_search.txt');
if append, fid = fopen(file, 'a'); else, fid = fopen(file, 'w'); end
algos = {'csminwel', 'newrat'};
fprintf(fid, '== mode_compute=%d (%s), default set-up, from the initial values of estimated_params\n', mc, algos{mc - 3});
fprintf(fid, 'Dynare %s, MATLAB %s, %s, %s; MATLAB dynare() call %.1f s, optimizer runtime %.1f s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')), elapsed, info.runtime);
fprintf(fid, 'log posterior kernel at the initial values %.10f, at the end point %.10f\n', -f0, logpost);
fprintf(fid, 'iterations %d, function evaluations %d, exitflag %d, message: %s\n', info.iterations, info.funcCount, info.exitflag, info.message);
fprintf(fid, 'Laplace approximation of the log data density %.10f\n', oo_.MarginalDensity.LaplaceApproximation);
ev = eig(hh);
fprintf(fid, 'hessian (hh of the mode file): smallest eigenvalue %.6g, largest %.6g, positive definite: %d\n', min(ev), max(ev), all(ev > 0));
fprintf(fid, '\nlast lines of the console output:\n%s\n\n', strjoin(lines(max(1, end-40):end), newline));
fclose(fid);
fprintf('make_mode_fixtures: done (%d)\n', mc);
