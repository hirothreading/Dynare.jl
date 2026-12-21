% MATLAB Dynare 7.2 reference fixtures for the smoother of the estimation command with the diffuse filter (lik_init = 3)
% and for smoother2histval(outfile = ...) (README.md). Run through run_matlab.sh. Uses MATLAB Dynare 7.2 routines only;
% no expected value is typed in here.
%
% Each run is a copy <run>_x.mod of <run>.mod with `options_.riccati_tol = -1` (the full Kalman filter in every period, as
% Dynare.jl) set in a verbatim block before the estimation command.
%
% Output (OUT_DIR):
%   fixtures_values.csv   ragged rows, no header: run,object,name,v1,... (%.17g)
%   fixtures_info.csv     run,kind,name,value: options as the code sees them, sizes, messages, file contents, errors
%   matlab_fs_hv_42.mat, matlab_fs_hv_swap.mat, matlab_fs_hv_last.mat   the files smoother2histval(outfile=...) wrote
addpath(pwd);
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR is not set');
global M_ oo_ options_ estim_params_ bayestopt_
t_total = tic;

FS = {'m', 'P', 'c', 'k', 'y', 'gy_obs', 'gp_obs'};
TM = {'y', 'ygap', 'ypot', 'infl', 'r'};
% run, selected variables, likelihood points ('' none; 'init' the initial values and the prior mean)
runs = {
 'tm_est', TM, 'init';
 'tm_est_ka4', TM, 'init';
 'tm_est_2obs', TM, 'init';
 'fs_diffuse', FS, '';
 'fs_nodiffuse', FS, '';
 'fs_s2h', FS, ''};
if ~isempty(getenv('ONLY')), k = ismember(runs(:, 1), strsplit(getenv('ONLY'), ',')); runs = runs(k, :); end
fv = fopen(fullfile(outdir, 'fixtures_values.csv'), 'w');
fi = fopen(fullfile(outdir, 'fixtures_info.csv'), 'w');
fx('header', fv, 'Estimation smoother with the diffuse filter, smoother2histval(outfile): ragged rows without header: run,object,name,values.', 'make_fixtures.m');
fx('header', fi, 'Information on the estimation_options3 fixtures: run,kind,name,value.', 'make_fixtures.m');
fprintf(fi, 'run,kind,name,value\n');
for r = 1:size(runs, 1)
    [name, vars, lik] = runs{r, :};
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
        log = evalc('dynare([name ''_x''], ''noclearall'', ''nograph'')');
    catch ME
        msg = strrep(strrep(ME.message, newline, ' '), ',', ';');
        fprintf(fi, '%s,error,dynare,%s\n', name, msg);
        continue
    end
    fprintf(fi, '%s,option,seconds,%.2f\n', name, toc(t0));
    fprintf(fi, '%s,message,switching_to_univariate,%d\n', name, contains(log, 'Switching to univariate'));
    fprintf(fi, '%s,option,lik_init,%d\n%s,option,kalman_algo,%d\n%s,option,diffuse_filter,%d\n%s,option,first_obs,%d\n%s,option,nobs,%d\n', ...
        name, options_.lik_init, name, options_.kalman_algo, name, options_.diffuse_filter, name, options_.first_obs, name, options_.nobs);
    fprintf(fi, '%s,option,filtered_vars,%d\n%s,option,filter_step_ahead,%s\n%s,option,nk,%s\n', ...
        name, options_.filtered_vars, name, strtrim(sprintf('%d ', options_.filter_step_ahead)), name, strtrim(sprintf('%d ', options_.nk)));
    nm = cellstr(M_.endo_names); nx = cellstr(M_.exo_names);
    pnames = bayestopt_.name(:);
    for i = 1:numel(pnames), fprintf(fi, '%s,parameter,%d,%s\n', name, i, pnames{i}); end
    % the smoother
    fns = {'SmoothedVariables', 'UpdatedVariables', 'FilteredVariables', 'SmoothedShocks', 'SmoothedMeasurementErrors'};
    for q = 1:numel(fns)
        if ~isfield(oo_, fns{q}), fprintf(fi, '%s,absent,%s,\n', name, fns{q}); continue, end
        s = oo_.(fns{q}); f = fieldnames(s);
        if any(strcmp(fns{q}, {'SmoothedShocks', 'SmoothedMeasurementErrors'})), pick = f; else, pick = intersect(vars, f, 'stable'); end
        for i = 1:numel(pick), fx('row', fv, sprintf('%s,%s,%s', name, fns{q}, pick{i}), s.(pick{i})); end
        fprintf(fi, '%s,size,%s,%d fields; first has %d values\n', name, fns{q}, numel(f), numel(s.(f{1})));
    end
    if isfield(oo_, 'Smoother')
        fprintf(fi, '%s,field,Smoother,%s\n', name, strjoin(fieldnames(oo_.Smoother)', ' '));
        if isfield(oo_.Smoother, 'Constant')
            for i = 1:numel(nm)
                c = oo_.Smoother.Constant.(nm{i});
                fx('row', fv, sprintf('%s,Smoother.Constant,%s', name, nm{i}), c(1));
                if any(c ~= c(1)), fprintf(fi, '%s,warning,Smoother.Constant,%s not constant in time\n', name, nm{i}); end
            end
        end
        if isfield(oo_.Smoother, 'Trend')
            f = fieldnames(oo_.Smoother.Trend);
            for i = 1:numel(f), fx('row', fv, sprintf('%s,Smoother.Trend,%s', name, f{i}), oo_.Smoother.Trend.(f{i})); end
        end
        if isfield(oo_.Smoother, 'SteadyState'), fx('row', fv, sprintf('%s,Smoother.SteadyState,all', name), oo_.Smoother.SteadyState); end
        if isfield(oo_.Smoother, 'TrendCoeffs'), fx('row', fv, sprintf('%s,Smoother.TrendCoeffs,all', name), oo_.Smoother.TrendCoeffs); end
        if isfield(oo_.Smoother, 'Init_State_Vector'), fx('row', fv, sprintf('%s,Smoother.Init_State_Vector,all', name), oo_.Smoother.Init_State_Vector); end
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
    % log likelihood, log prior and log posterior kernel at fixed points
    if ~isempty(lik)
        [x_init, ~, ~, ~, ~] = set_prior(estim_params_, M_, options_);
        points = {'initial_values', x_init(:); 'prior_mean', bayestopt_.p1(:)};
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
    % smoother2histval(outfile = ...): the files, and the histval that histval_file reads back
    if strcmp(name, 'fs_s2h')
        for f = {'fs_hv_42', 'fs_hv_swap', 'fs_hv_last'}
            d = load([f{1} '.mat']);
            copyfile([f{1} '.mat'], fullfile(outdir, ['matlab_' f{1} '.mat']));
            fprintf(fi, '%s,file,%s,variables %s\n', name, f{1}, strjoin(sort(fieldnames(d))', ' '));
            fprintf(fi, '%s,file_INIT__,%s,%s\n', name, f{1}, d.INIT__);
            fprintf(fi, '%s,file_FREQ__,%s,%d\n', name, f{1}, d.FREQ__);
            fprintf(fi, '%s,file_size,%s,%dx%d\n', name, f{1}, size(d.DATA__, 1), size(d.DATA__, 2));
            for i = 1:numel(d.NAMES__)
                fprintf(fi, '%s,file_name,%s,%d %s\n', name, f{1}, i, d.NAMES__{i});
                fx('row', fv, sprintf('%s,file.%s,%s', name, f{1}, d.NAMES__{i}), d.DATA__(:, i));
            end
        end
        fprintf(fi, '%s,size,endo_histval,%dx%d\n', name, size(M_.endo_histval, 1), size(M_.endo_histval, 2));
        for i = 1:numel(nm), fx('row', fv, sprintf('%s,endo_histval,%s', name, nm{i}), M_.endo_histval(i, :)); end
        for i = 1:numel(nx), fx('row', fv, sprintf('%s,exo_histval,%s', name, nx{i}), M_.exo_histval(i, :)); end
    end
end
fprintf(fi, 'all,option,seconds_total,%.1f\n', toc(t_total));
fclose(fv); fclose(fi);
fprintf('make_fixtures: done\n');
