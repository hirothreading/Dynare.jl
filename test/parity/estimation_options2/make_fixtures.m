% MATLAB Dynare 7.2 reference fixtures for the estimation options prefilter, loglinear, logdata, filtered_vars,
% filter_covariance, filter_decomposition and mode_check (README.md). Run through run_matlab.sh. Uses MATLAB Dynare 7.2
% routines only; no expected value is typed in here.
%
% Each run is a copy <run>_x.mod of <run>.mod with `options_.riccati_tol = -1` (the full Kalman filter in every period,
% as Dynare.jl) set in a verbatim block before the estimation command.
%
% Output (OUT_DIR):
%   fs2000_gross_data.csv, fs2000_log_data.csv  inputs: 1 + the values of fs2000_data.csv (gross growth rates), and their
%                         logarithm (for loglinear and loglinear, logdata)
%   fixtures_values.csv   ragged rows, no header: run,object,name,v1,... (%.17g)
%   fixtures_info.csv     run,kind,name,value: options as the code sees them, sizes, errors, parameter names
addpath(pwd);
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR is not set');
global M_ oo_ options_ estim_params_ bayestopt_
t_total = tic;

% inputs of the loglinear runs
d = readmatrix('fs2000_data.csv', 'NumHeaderLines', 1);
gross = 1 + d;
write_data(fullfile(outdir, 'fs2000_gross_data.csv'), gross);
write_data('fs2000_gross_data.csv', gross);
write_data(fullfile(outdir, 'fs2000_log_data.csv'), log(gross));
write_data('fs2000_log_data.csv', log(gross));

FS = {'m', 'P', 'c', 'k', 'y', 'gy_obs', 'gp_obs'};
SW = {'y', 'c', 'inve', 'dy', 'dc', 'robs', 'pinfobs', 'labobs'};
% run, selected variables, variables of the shock decomposition, likelihood points ('' none; 'mode' the mode file's point
% and the prior mean; 'init' the initial values and the prior mean)
runs = {
 'fs_pref', FS, {'y', 'gy_obs'}, 'mode';
 'fs_pref_error', FS, {}, '';
 'fs_loglin', FS, {'y', 'gy_obs'}, 'mode';
 'fs_logdata', FS, {}, 'mode';
 'fs_loglin_pref_error', FS, {}, '';
 'fs_filt', FS, {'y', 'gy_obs'}, '';
 'fs_filt3', FS, {'y', 'gy_obs'}, '';
 'fs_mc', FS, {}, '';
 'fs_mc_opts', FS, {}, '';
 'fs_mc_inf', FS, {}, '';
 'fs_mc_loglin', FS, {}, '';
 'sw_filt', SW, {'y', 'dy'}, '';
 'sw_pref_error', SW, {}, '';
 'sw_pref', SW, {'y', 'dy'}, 'init';
 'sw_mc', SW, {}, ''};
if ~isempty(getenv('ONLY')), k = ismember(runs(:, 1), strsplit(getenv('ONLY'), ',')); runs = runs(k, :); end
fv = fopen(fullfile(outdir, 'fixtures_values.csv'), 'w');
fi = fopen(fullfile(outdir, 'fixtures_info.csv'), 'w');
fx('header', fv, 'Estimation options (prefilter, loglinear, filter_covariance, filter_decomposition, mode_check): ragged rows without header: run,object,name,values.', 'make_fixtures.m');
fx('header', fi, 'Information on the estimation_options2 fixtures: run,kind,name,value.', 'make_fixtures.m');
fprintf(fi, 'run,kind,name,value\n');
for r = 1:size(runs, 1)
    [name, vars, dvars, lik] = runs{r, :};
    src = fileread([name '.mod']);
    k = strfind(src, 'estimation(');
    assert(numel(k) == 1, 'one estimation command expected');
    fid = fopen([name '_x.mod'], 'w');
    fprintf(fid, '%s', [src(1:k-1) sprintf('verbatim;\noptions_.riccati_tol = -1;\nend;\n') src(k:end)]);
    fclose(fid);
    fx('clear');
    global M_ oo_ options_ estim_params_ bayestopt_ %#ok<REDEFGL>
    t0 = tic;
    try
        dynare([name '_x'], 'noclearall', 'nograph');
    catch ME
        msg = strrep(strrep(ME.message, newline, ' '), ',', ';');
        fprintf(fi, '%s,error,dynare,%s\n', name, msg);
        continue
    end
    fprintf(fi, '%s,option,seconds,%.2f\n', name, toc(t0));
    fprintf(fi, '%s,option,prefilter,%d\n%s,option,loglinear,%d\n%s,option,logdata,%d\n%s,option,riccati_tol,%g\n', ...
        name, options_.prefilter, name, options_.loglinear, name, options_.logdata, name, options_.riccati_tol);
    fprintf(fi, '%s,option,filtered_vars,%d\n%s,option,filter_step_ahead,%s\n%s,option,nk,%s\n%s,option,filter_covariance,%d\n%s,option,filter_decomposition,%d\n', ...
        name, options_.filtered_vars, name, strtrim(sprintf('%d ', options_.filter_step_ahead)), name, strtrim(sprintf('%d ', options_.nk)), ...
        name, options_.filter_covariance, name, options_.filter_decomposition);
    fprintf(fi, '%s,option,mode_check,%d\n%s,option,mode_check.neighbourhood_size,%g\n%s,option,mode_check.symmetric_plots,%d\n%s,option,mode_check.number_of_points,%d\n', ...
        name, options_.mode_check.status, name, options_.mode_check.neighbourhood_size, name, options_.mode_check.symmetric_plots, name, options_.mode_check.number_of_points);
    nm = cellstr(M_.endo_names); nx = cellstr(M_.exo_names);
    pnames = bayestopt_.name(:);
    for i = 1:numel(pnames), fprintf(fi, '%s,parameter,%d,%s\n', name, i, pnames{i}); end
    if isfield(oo_, 'posterior') && isfield(oo_.posterior, 'optimization') && ~isempty(oo_.posterior.optimization.mode)
        fx('row', fv, sprintf('%s,posterior_mode,all', name), oo_.posterior.optimization.mode);
    end
    % the smoother
    fns = {'SmoothedVariables', 'UpdatedVariables', 'FilteredVariables', 'SmoothedShocks'};
    for q = 1:numel(fns)
        if ~isfield(oo_, fns{q}), fprintf(fi, '%s,absent,%s,\n', name, fns{q}); continue, end
        s = oo_.(fns{q}); f = fieldnames(s);
        if strcmp(fns{q}, 'SmoothedShocks'), pick = f; else, pick = intersect(vars, f, 'stable'); end
        for i = 1:numel(pick), fx('row', fv, sprintf('%s,%s,%s', name, fns{q}, pick{i}), s.(pick{i})); end
        fprintf(fi, '%s,size,%s,%d fields; first has %d values\n', name, fns{q}, numel(f), numel(s.(f{1})));
    end
    if isfield(oo_, 'Smoother')
        fprintf(fi, '%s,field,Smoother,%s\n', name, strjoin(fieldnames(oo_.Smoother)', ' '));
        if isfield(oo_.Smoother, 'loglinear'), fprintf(fi, '%s,option,Smoother.loglinear,%d\n', name, oo_.Smoother.loglinear); end
        if isfield(oo_.Smoother, 'Constant')
            for i = 1:numel(nm)
                c = oo_.Smoother.Constant.(nm{i});
                fx('row', fv, sprintf('%s,Smoother.Constant,%s', name, nm{i}), c(1));
                if any(c ~= c(1)), fprintf(fi, '%s,warning,Smoother.Constant,%s not constant in time\n', name, nm{i}); end
            end
        end
        if isfield(oo_.Smoother, 'SteadyState'), fx('row', fv, sprintf('%s,Smoother.SteadyState,all', name), oo_.Smoother.SteadyState); end
        if isfield(oo_.Smoother, 'Init_State_Vector'), fx('row', fv, sprintf('%s,Smoother.Init_State_Vector,all', name), oo_.Smoother.Init_State_Vector); end
        if isfield(oo_.Smoother, 'Variance')
            V = oo_.Smoother.Variance;   % declaration order, all endogenous, periods 1..T+1
            fprintf(fi, '%s,size,Smoother.Variance,%s\n', name, strtrim(sprintf('%dx', size(V))));
            for i = 1:numel(vars)
                j = find(strcmp(vars{i}, nm), 1);
                fx('row', fv, sprintf('%s,Smoother.Variance.diag,%s', name, vars{i}), squeeze(V(j, j, :)));
            end
            for t = unique([1 2 size(V, 3)])
                fx('row', fv, sprintf('%s,Smoother.Variance.period%d,all_columnwise', name, t), V(:, :, t));
            end
        end
    end
    if isfield(oo_, 'FilteredVariablesKStepAhead')
        K = oo_.FilteredVariablesKStepAhead;
        fprintf(fi, '%s,size,FilteredVariablesKStepAhead,%s\n', name, strtrim(sprintf('%dx', size(K))));
        for k = 1:size(K, 1)
            for i = 1:numel(vars)
                j = find(strcmp(vars{i}, nm), 1);
                fx('row', fv, sprintf('%s,FilteredVariablesKStepAhead.step%d,%s', name, options_.filter_step_ahead(k), vars{i}), squeeze(K(k, j, :)));
            end
        end
    end
    if isfield(oo_, 'FilteredVariablesKStepAheadVariances')
        K = oo_.FilteredVariablesKStepAheadVariances;
        fprintf(fi, '%s,size,FilteredVariablesKStepAheadVariances,%s\n', name, strtrim(sprintf('%dx', size(K))));
        for k = 1:size(K, 1)
            for i = 1:numel(vars)
                j = find(strcmp(vars{i}, nm), 1);
                fx('row', fv, sprintf('%s,FilteredVariablesKStepAheadVariances.step%d.diag,%s', name, options_.filter_step_ahead(k), vars{i}), squeeze(K(k, j, j, :)));
            end
            % one off-diagonal element: the first two selected variables
            j1 = find(strcmp(vars{1}, nm), 1); j2 = find(strcmp(vars{2}, nm), 1);
            fx('row', fv, sprintf('%s,FilteredVariablesKStepAheadVariances.step%d.offdiag,%s|%s', name, options_.filter_step_ahead(k), vars{1}, vars{2}), squeeze(K(k, j1, j2, :)));
        end
    end
    if isfield(oo_, 'FilteredVariablesShockDecomposition')
        K = oo_.FilteredVariablesShockDecomposition;
        fprintf(fi, '%s,size,FilteredVariablesShockDecomposition,%s\n', name, strtrim(sprintf('%dx', size(K))));
        for k = 1:size(K, 1)
            for i = 1:numel(dvars)
                j = find(strcmp(dvars{i}, nm), 1);
                for s = 1:size(K, 3)
                    fx('row', fv, sprintf('%s,FilteredVariablesShockDecomposition.step%d.%s,%s', name, options_.filter_step_ahead(k), nx{s}, dvars{i}), squeeze(K(k, j, s, :)));
                end
            end
        end
    end
    % log likelihood, log prior and log posterior kernel at fixed points
    if ~isempty(lik)
        if strcmp(lik, 'mode')
            points = {'mode_file', oo_.posterior.optimization.mode(:)};
        else
            [x_init, ~, ~, ~, ~] = set_prior(estim_params_, M_, options_);
            points = {'initial_values', x_init(:)};
        end
        points(end+1, :) = {'prior_mean', bayestopt_.p1(:)};
        for p = 1:size(points, 1)
            x = points{p, 2};
            [fval, info, lprior] = eval_point(x, M_, estim_params_, oo_, options_, bayestopt_);
            fx('row', fv, sprintf('%s,point.%s,all', name, points{p, 1}), x);
            fprintf(fi, '%s,likelihood_info,%s,%d\n', name, points{p, 1}, info(1));
            if info(1) == 0
                fx('row', fv, sprintf('%s,logprior,%s', name, points{p, 1}), lprior);
                fx('row', fv, sprintf('%s,loglik,%s', name, points{p, 1}), -fval - lprior);
                fx('row', fv, sprintf('%s,logpost,%s', name, points{p, 1}), -fval);
            end
        end
    end
    % mode_check: the data mode_check.m saves for its plots (mcheck.cross.<name> = [grid, log posterior, log likelihood
    % kernel], mcheck.emode.<name> = the mode)
    if options_.mode_check.status
        f = fullfile(M_.dname, 'graphs', [M_.fname '_check_plot_data.mat']);
        if ~isfile(f), fprintf(fi, '%s,error,mode_check,no %s\n', name, f); continue, end
        mc = load(f); mc = mc.mcheck;
        cn = fieldnames(mc.cross);
        assert(numel(cn) == numel(pnames), 'one mode_check field per parameter expected');
        for i = 1:numel(cn)
            c = mc.cross.(cn{i});
            fprintf(fi, '%s,mode_check_name,%d,%s\n', name, i, cn{i});
            fprintf(fi, '%s,mode_check_points,%d,%d\n', name, i, size(c, 1));
            fx('row', fv, sprintf('%s,mode_check.grid,%d', name, i), c(:, 1));
            fx('row', fv, sprintf('%s,mode_check.logpost,%d', name, i), c(:, 2));
            if size(c, 2) > 2, fx('row', fv, sprintf('%s,mode_check.loglik_kernel,%d', name, i), c(:, 3)); end
            fx('row', fv, sprintf('%s,mode_check.mode,%d', name, i), mc.emode.(cn{i}));
        end
    end
end
fprintf(fi, 'all,option,seconds_total,%.1f\n', toc(t_total));
fclose(fv); fclose(fi);
fprintf('make_fixtures: done\n');

function write_data(file, x)
fid = fopen(file, 'w');
fprintf(fid, 'gy_obs,gp_obs\n');
fprintf(fid, '%.17g,%.17g\n', x');
fclose(fid);
end
