% MATLAB Dynare 7.2 reference fixtures for calib_smoother (README.md). Run through run_matlab.sh. Uses MATLAB Dynare 7.2 routines only;
% no expected value is typed in. fs2000 and Smets-Wouters (2007) at their calibration (calib_smoother = evaluate_smoother('calibration'):
% DsgeSmoother at M_.params), and NKM with OccBin (occbin.DSGE_smoother).
%
% Output (OUT_DIR):
%   fixtures_cs.csv       ragged rows, no header: run,object,variable,v1..vT (SmoothedVariables, UpdatedVariables, FilteredVariables,
%                         SmoothedShocks, SmoothedMeasurementErrors, Smoother.Constant, FilteredVariablesKStepAhead.step<k> (levels,
%                         T+k values), FilteredVariablesKStepAheadVariances.step<k> (diagonal), FilteredVariablesShockDecomposition ...)
%   fixtures_cs_info.csv  run,kind,name,value : sizes of the stored fields, flags (OccBin), options, errors, steady state
%   cs_checks.txt         dating check of the smoothed shocks (state equation residuals for shocks dated t-1, t, t+1), sizes
% Thinned (size): the variables listed in VARS below for each model (all shocks), the full list of fields only in info.
% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m: the .orig-72 copies of the locally patched files of the install,
% PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"); the status text goes into the header of each fixture.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
addpath(pwd);
outdir = getenv('OUT_DIR');
global M_ oo_ options_ estim_params_ bayestopt_
t_total = tic;
FS = {'m', 'k', 'y', 'gy_obs', 'gp_obs'};
SW = {'y', 'c', 'inve', 'dy', 'robs', 'pinfobs'};
NK = {'c', 'inom', 'inomnot', 'pi', 'y', 'yg'};
runs = {
 'fs_cs', FS; 'fs_cs_filt', FS; 'fs_cs_prefilter', FS; 'fs_cs_window', FS; 'fs_cs_nobs_range', FS; 'fs_cs_redux', FS; 'fs_cs_ka3', FS; 'fs_cs_ka4', FS; 'fs_cs_ka2', FS; ...
 'fs_cs_prior_mean', FS; 'fs_cs_prior_mode', FS; 'fs_cs_covdec', FS; 'fs_cs_initstate', FS; 'sw_cs', SW; 'sw_cs_redux', SW; ...
 'nkm_cs_pkf', NK; 'nkm_cs_pkf_filt', NK; 'nkm_cs_ivf', NK; 'nkm_cs_linear', NK};
if ~isempty(getenv('ONLY')), k = ismember(runs(:, 1), strsplit(getenv('ONLY'), ',')); runs = runs(k, :); end
fv = fopen(fullfile(outdir, 'fixtures_cs.csv'), 'w');
fi = fopen(fullfile(outdir, 'fixtures_cs_info.csv'), 'w');
fc = fopen(fullfile(outdir, 'cs_checks.txt'), 'w');
fx('header', fv, 'Smoother results of calib_smoother, ragged rows without header: run,object,variable,values.', 'make_fixtures.m', stock_status);
fx('header', fi, 'Information on the calib_smoother fixtures: run,kind,name,value.', 'make_fixtures.m', stock_status);
fprintf(fi, 'run,kind,name,value\n');
fx('header', fc, 'Dating of the smoothed shocks and sizes, calib_smoother fixtures.', 'make_fixtures.m', stock_status);
for r = 1:size(runs, 1)
    name = runs{r, 1}; vars = runs{r, 2};
    fx('clear');
    global M_ oo_ options_ estim_params_ bayestopt_ %#ok<REDEFGL>
    t0 = tic;
    try
        dynare(name, 'noclearall', 'nograph');
    catch ME
        msg = strrep(strrep(ME.message, newline, ' '), ',', ';');
        fprintf(fi, '%s,error,dynare,%s\n', name, msg); fprintf(fc, '%s: ERROR %s\n', name, msg);
        continue
    end
    fprintf(fi, '%s,option,seconds,%.2f\n', name, toc(t0));
    fprintf(fi, '%s,option,nobs,%s\n%s,option,first_obs,%d\n%s,option,prefilter,%d\n%s,option,kalman_algo,%d\n%s,option,smoother_redux,%d\n', ...
        name, strtrim(sprintf('%d ', options_.nobs)), name, options_.first_obs, name, options_.prefilter, name, options_.kalman_algo, name, options_.smoother_redux);
    fprintf(fi, '%s,option,filtered_vars,%d\n%s,option,filter_step_ahead,%s\n%s,option,parameter_set,%s\n%s,option,occbin_smoother_status,%d\n', ...
        name, options_.filtered_vars, name, strtrim(sprintf('%d ', options_.filter_step_ahead)), name, options_.parameter_set, name, options_.occbin.smoother.status);
    if ~isfield(oo_, 'SmoothedVariables')
        fprintf(fi, '%s,error,smoother,no oo_.SmoothedVariables\n', name); continue
    end
    nm = cellstr(M_.endo_names); nx = cellstr(M_.exo_names);
    T = numel(oo_.SmoothedVariables.(vars{1}));
    fprintf(fi, '%s,size,SmoothedVariables,%d periods\n', name, T);
    fns = {'SmoothedVariables', 'UpdatedVariables', 'FilteredVariables', 'SmoothedMeasurementErrors', 'SmoothedShocks'};
    for q = 1:numel(fns)
        if ~isfield(oo_, fns{q}), fprintf(fi, '%s,absent,%s,\n', name, fns{q}); continue, end
        s = oo_.(fns{q}); f = fieldnames(s);
        if strcmp(fns{q}, 'SmoothedShocks') || strcmp(fns{q}, 'SmoothedMeasurementErrors'), pick = f; else, pick = intersect(vars, f, 'stable'); end
        for i = 1:numel(pick), fx('row', fv, sprintf('%s,%s,%s', name, fns{q}, pick{i}), s.(pick{i})); end
        fprintf(fi, '%s,size,%s,%d fields; first has %d values\n', name, fns{q}, numel(f), numel(s.(f{1})));
    end
    if isfield(oo_, 'Smoother')
        sf = fieldnames(oo_.Smoother);
        fprintf(fi, '%s,field,Smoother,%s\n', name, strjoin(sf', ' '));
        if isfield(oo_.Smoother, 'Constant')
            for i = 1:numel(vars), fx('row', fv, sprintf('%s,Smoother.Constant,%s', name, vars{i}), oo_.Smoother.Constant.(vars{i})(1)); end
            fx('row', fv, sprintf('%s,Smoother.Constant.length,all', name), numel(oo_.Smoother.Constant.(vars{1})));
        end
        if isfield(oo_.Smoother, 'SteadyState'), fx('row', fv, sprintf('%s,Smoother.SteadyState,all_endo_in_declaration_order', name), oo_.Smoother.SteadyState); end
        if isfield(oo_.Smoother, 'TrendCoeffs'), fx('row', fv, sprintf('%s,Smoother.TrendCoeffs,all_endo_in_declaration_order', name), oo_.Smoother.TrendCoeffs); end
        if isfield(oo_.Smoother, 'Variance'), fprintf(fi, '%s,size,Smoother.Variance,%s\n', name, strtrim(sprintf('%dx', size(oo_.Smoother.Variance)))); end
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
        end
    end
    if isfield(oo_, 'FilteredVariablesShockDecomposition')
        K = oo_.FilteredVariablesShockDecomposition;
        fprintf(fi, '%s,size,FilteredVariablesShockDecomposition,%s\n', name, strtrim(sprintf('%dx', size(K))));
        j = find(strcmp(vars{3}, nm), 1);
        for k = 1:size(K, 1)
            for s = 1:size(K, 3)
                fx('row', fv, sprintf('%s,FilteredVariablesShockDecomposition.step%d.component%d,%s', name, options_.filter_step_ahead(k), s, vars{3}), squeeze(K(k, j, s, :)));
            end
        end
    end
    if isfield(oo_, 'occbin') && isfield(oo_.occbin, 'smoother')
        sm = oo_.occbin.smoother;
        for fl = {'error_flag', 'warning_flag'}
            if isfield(sm, fl{1}), fprintf(fi, '%s,occbin,%s,%s\n', name, fl{1}, strtrim(sprintf('%d ', sm.(fl{1})))); end
        end
        for h = {'regime_history', 'realtime_regime_history'}
            if isfield(sm, h{1})
                rh = sm.(h{1}); b = zeros(1, numel(rh));
                for t = 1:numel(rh), b(t) = rh(t).regime(1) == 1 && rh(t).regimestart(1) == 1; end
                fprintf(fi, '%s,occbin,%s_binding_periods,%s\n', name, h{1}, strtrim(sprintf('%d ', find(b))));
                fx('row', fv, sprintf('%s,occbin.%s.regime_and_start,per_period_regime1_then_start1', name, h{1}), [arrayfun(@(t) rh(t).regime(1), 1:numel(rh)), arrayfun(@(t) rh(t).regimestart(1), 1:numel(rh))]);
            end
        end
    end
    % dating check of the shocks (linear runs only): state equation s_t = ghx s_{t-1} + ghu eps_t
    if ~options_.occbin.smoother.status && isfield(oo_.Smoother, 'Constant') && isfield(oo_, 'dr') && isfield(oo_.dr, 'ghx')
        n = M_.endo_nbr; S = zeros(n, T);
        for i = 1:n
            S(i, :) = (oo_.SmoothedVariables.(nm{i}) - oo_.Smoother.Constant.(nm{i}))';
        end
        E = zeros(M_.exo_nbr, T);
        for i = 1:M_.exo_nbr, E(i, :) = oo_.SmoothedShocks.(nx{i})'; end
        Sd = S(oo_.dr.order_var, :);
        Sp = Sd(M_.nstatic + (1:M_.nspred), :);
        res = @(lag) max(max(abs(Sd(:, 3:T-1) - oo_.dr.ghx * Sp(:, 2:T-2) - oo_.dr.ghu * E(:, (3:T-1) + lag))));
        fprintf(fc, '%s: state equation residual s_t - ghx s_{t-1} - ghu eps_{t+lag}: lag -1: %.3g, lag 0: %.3g, lag +1: %.3g\n', name, res(-1), res(0), res(1));
    end
end
fprintf(fc, 'total time %.1f s\n', toc(t_total));
fclose(fv); fclose(fi); fclose(fc);
fprintf('make_fixtures: done\n');
