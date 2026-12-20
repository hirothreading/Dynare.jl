% MATLAB Dynare 7.2 reference fixtures for conditional_forecast_paths + conditional_forecast (README.md). Run through run_matlab.sh.
% Uses MATLAB Dynare 7.2 routines only; no expected value is typed in. The confidence bands come from random draws: a patched COPY
% of +conditional_forecasts/run.m (in the temporary folder only; the two randn calls replaced by cf_randn, which records the draws
% and consumes the stream exactly as randn does) records the draws of every run; fixtures_cf_draws.csv holds them. With
% set_dynare_seed(5) in the .mod the same draws come out in every run with the same dimensions (checked).
%
% Output (OUT_DIR):
%   fixtures_cf.csv       ragged rows, no header: run,object,variable,v1..vT . Objects (variable = endogenous name, or shock name for
%                         controlled_exo): cond.Mean, cond.ci_lo, cond.ci_hi, uncond.Mean, uncond.ci_lo, uncond.ci_hi (periods+1 values,
%                         the first is the steady state / initial point), controlled_exo.Mean/ci_lo/ci_hi (constrained periods)
%   fixtures_cf_info.csv  run,kind,name,value : constrained variables and paths, instruments, options as passed to the command, errors
%   fixtures_cf_draws.csv key,loop,replication,v1..vn : randn(M_.exo_nbr,periods) column-major; loop 1 = draws of the conditional
%                         simulations, loop 2 = of the unconditional ones; key = <exo_nbr>x<periods>x<replic>, seed 5
%   cf_checks.txt         replay checks (reseeding reproduces the recorded draws), controlled paths reached
addpath(pwd);
outdir = getenv('OUT_DIR');
global M_ oo_ options_ estim_params_ bayestopt_ CFDRAWS
t_total = tic;
runs = {'fs_cf_cal', 'fs_cf_cal_conf', 'fs_cf_cal_default', 'fs_cf_cal_two', 'fs_cf_cal_histval', 'fs_cf_est', 'fs_cf_est_calib', ...
        'sw_cf_est', 'sw_cf_cal', 'sw_cf_est_two'};
if ~isempty(getenv('ONLY')), runs = strsplit(getenv('ONLY'), ','); end
% patched copy of the package
dynroot = fileparts(which('dynare'));
copyfile(fullfile(dynroot, '+conditional_forecasts'), fullfile(pwd, '+conditional_forecasts'));
t = fileread(fullfile(pwd, '+conditional_forecasts', 'run.m'));
assert(numel(strfind(t, 'randn(ExoSize,options_cond_fcst.periods)')) == 2);
t = strrep(t, 'randn(ExoSize,options_cond_fcst.periods)', 'cf_randn(ExoSize,options_cond_fcst.periods)');
fid = fopen(fullfile(pwd, '+conditional_forecasts', 'run.m'), 'w'); fprintf(fid, '%s', t); fclose(fid);
rehash path; clear functions
fv = fopen(fullfile(outdir, 'fixtures_cf.csv'), 'w');
fi = fopen(fullfile(outdir, 'fixtures_cf_info.csv'), 'w');
fd = fopen(fullfile(outdir, 'fixtures_cf_draws.csv'), 'w');
fc = fopen(fullfile(outdir, 'cf_checks.txt'), 'w');
fx('header', fv, 'oo_.conditional_forecast of the conditional forecast fixtures, ragged rows without header: run,object,variable,values.', 'make_fixtures.m');
fx('header', fi, 'Information on the conditional forecast fixtures: run,kind,name,value.', 'make_fixtures.m');
fprintf(fi, 'run,kind,name,value\n');
fx('header', fd, 'Standard normal draws of the conditional forecast simulations, one row per replication: key,loop,replication,values (randn(exo_nbr,periods) column-major). Seed 5 (set_dynare_seed(5)).', 'make_fixtures.m');
fx('header', fc, 'Checks of the conditional forecast fixtures.', 'make_fixtures.m');
seen = containers.Map();
for r = 1:numel(runs)
    name = runs{r};
    fx('clear');
    global M_ oo_ options_ estim_params_ bayestopt_ CFDRAWS %#ok<REDEFGL>
    CFDRAWS = {};
    t0 = tic;
    try
        dynare(name, 'noclearall', 'nograph');
    catch ME
        msg = strrep(strrep(ME.message, newline, ' '), ',', ';');
        fprintf(fi, '%s,error,dynare,%s\n', name, msg); fprintf(fc, '%s: ERROR %s\n', name, msg);
        continue
    end
    el = toc(t0);
    C = oo_.conditional_forecast;
    nm = cellstr(M_.endo_names); nx = cellstr(M_.exo_names);
    cv = evalin('base', 'constrained_vars_'); cp = evalin('base', 'constrained_paths_'); oc = evalin('base', 'options_cond_fcst_');
    fprintf(fi, '%s,constrained_vars,index_in_M_.endo_names,%s\n', name, strtrim(sprintf('%d ', cv)));
    for i = 1:numel(cv), fx('row', fi, sprintf('%s,constrained_path,%s', name, nm{cv(i)}), cp(i, :)); end
    fprintf(fi, '%s,option,parameter_set,%s\n%s,option,controlled_varexo,%s\n', name, oc.parameter_set, name, strjoin(oc.controlled_varexo, ' '));
    for f = {'periods', 'replic'}
        if isfield(oc, f{1}), fprintf(fi, '%s,option,%s,%d\n', name, f{1}, oc.(f{1})); else, fprintf(fi, '%s,option,%s,<not passed>\n', name, f{1}); end
    end
    if isfield(oc, 'conditional_forecast') && isfield(oc.conditional_forecast, 'conf_sig'), fprintf(fi, '%s,option,conf_sig,%.17g\n', name, oc.conditional_forecast.conf_sig); else, fprintf(fi, '%s,option,conf_sig,<not passed>\n', name); end
    fprintf(fi, '%s,option,seconds,%.2f\n', name, el);
    fprintf(fi, '%s,instruments,names,%s\n%s,controlled_variables,order_var_positions,%s\n', name, strjoin(C.instruments(:)', ' '), name, strtrim(sprintf('%d ', C.controlled_variables)));
    fprintf(fi, '%s,graph,title,%s\n', name, C.graph.title);
    for part = {'cond', 'uncond'}
        for v = 1:numel(nm)
            fx('row', fv, sprintf('%s,%s.Mean,%s', name, part{1}, nm{v}), C.(part{1}).Mean.(nm{v}));
            ci = C.(part{1}).ci.(nm{v});
            fx('row', fv, sprintf('%s,%s.ci_lo,%s', name, part{1}, nm{v}), ci(1, :));
            fx('row', fv, sprintf('%s,%s.ci_hi,%s', name, part{1}, nm{v}), ci(2, :));
        end
    end
    sh = fieldnames(C.controlled_exo_variables.Mean);
    for v = 1:numel(sh)
        fx('row', fv, sprintf('%s,controlled_exo.Mean,%s', name, sh{v}), C.controlled_exo_variables.Mean.(sh{v}));
        ci = C.controlled_exo_variables.ci.(sh{v});
        fx('row', fv, sprintf('%s,controlled_exo.ci_lo,%s', name, sh{v}), ci(1, :));
        fx('row', fv, sprintf('%s,controlled_exo.ci_hi,%s', name, sh{v}), ci(2, :));
    end
    % constrained paths reached?
    reach = 0;
    for i = 1:numel(cv)
        v = nm{cv(i)};
        L = sum(isfinite(cp(i, :)));
        reach = max(reach, max(abs(C.cond.Mean.(v)(2:1+L)' - cp(i, 1:L))));
    end
    fprintf(fc, '%s: max |mean conditional path - constrained path| over the constrained periods = %.3g (note: cv holds declaration-order indices; cond fields are per variable name)\n', name, reach);
    % draws
    nrep = oc.replic; npd = oc.periods; ne = M_.exo_nbr;
    key = sprintf('%dx%dx%d', ne, npd, nrep);
    assert(numel(CFDRAWS) == 2 * nrep, 'unexpected number of recorded draws');
    if ~isKey(seen, key)
        seen(key) = CFDRAWS;
        for k = 1:2*nrep
            fx('row', fd, sprintf('%s,%d,%d', key, 1 + (k > nrep), mod(k - 1, nrep) + 1), CFDRAWS{k}(:));
        end
        fprintf(fc, '%s: draws stored under key %s (%d x %d, %d + %d replications)\n', name, key, ne, npd, nrep, nrep);
    else
        prev = seen(key);
        fprintf(fc, '%s: draws identical to those stored under key %s: %d\n', name, key, isequal(prev, CFDRAWS));
    end
    % replay by reseeding
    set_dynare_seed(5);
    ok = true;
    for k = 1:2*nrep, ok = ok && isequal(randn(ne, npd), CFDRAWS{k}); end
    fprintf(fc, '%s: reseeding with set_dynare_seed(5) reproduces the recorded draws: %d\n', name, ok);
end
fprintf(fc, 'total time %.1f s\n', toc(t_total));
fclose(fv); fclose(fi); fclose(fd); fclose(fc);
fprintf('make_fixtures: done\n');
