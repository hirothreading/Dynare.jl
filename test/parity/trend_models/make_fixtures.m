% MATLAB Dynare 7.2 reference fixtures for the models with a stochastic trend with drift (README.md): steady with
% nocheck, stoch_simul with a unit root and calib_smoother with observation trends and the diffuse filter. Run through
% run_matlab.sh. Uses MATLAB Dynare 7.2 routines only; no expected value is typed in.
%
% Output (OUT_DIR):
%   fixtures_tm.csv       ragged rows, no header: run,object,variable,v1,... (%.17g)
%                         steady_state,<var>; ghx,<var> (row of oo_.dr.ghx in declaration order, columns: the state
%                         variables, names in info); ghu,<var>; eigval,abs (moduli, sorted); SmoothedVariables,<var>;
%                         UpdatedVariables,<var>; SmoothedShocks,<shock>; Smoother.Trend,<var>; Smoother.Constant,<var>;
%                         Smoother.TrendCoeffs,all_endo_in_declaration_order; Smoother.SteadyState,all...;
%                         Smoother.Init_State_Vector,all...
%   fixtures_tm_info.csv  run,kind,name,value : options as seen by the code, sizes, state variables, errors, messages
%                         of the run (lines of Dynare's log file that mention the steady state, the diffuse filter or a switch
%                         of algorithm)
addpath(pwd);
outdir = getenv('OUT_DIR');
global M_ oo_ options_ estim_params_ bayestopt_
runs = {'calib1_matlab', 'calib1_matlab_2obs', 'calib1_matlab_nodiffuse', 'calib1_matlab_noblock', 'calib1_noblock', ...
        'trend1_matlab', 'trend1_noblock'};
if ~isempty(getenv('ONLY')), runs = runs(ismember(runs, strsplit(getenv('ONLY'), ','))); end
fv = fopen(fullfile(outdir, 'fixtures_tm.csv'), 'w');
fi = fopen(fullfile(outdir, 'fixtures_tm_info.csv'), 'w');
fx('header', fv, 'Results of the trend models, ragged rows without header: run,object,variable,values.', 'make_fixtures.m');
fx('header', fi, 'Information on the trend-model fixtures: run,kind,name,value.', 'make_fixtures.m');
fprintf(fi, 'run,kind,name,value\n');
for r = 1:numel(runs)
    name = runs{r};
    fx('clear');
    global M_ oo_ options_ estim_params_ bayestopt_ %#ok<REDEFGL>
    failed = false;
    try
        dynare(name, 'noclearall', 'nograph');
    catch ME
        failed = true;
        msg = strrep(strrep(ME.message, newline, ' '), ',', ';');
    end
    % messages of the run (dynare.m keeps its own log file, <name>.log)
    txt = '';
    if exist([name '.log'], 'file'), txt = fileread([name '.log']); end
    lines = strsplit(txt, newline);
    for i = 1:numel(lines)
        l = strtrim(lines{i});
        if ~isempty(regexpi(l, 'steady|diffuse|switching|univariate|singular|residual|error|warning|impossible|blanchard|unit root|equation number|unproblematic', 'once')) ...
                && isempty(regexpi(l, '^(Computing|Normalizing|Finding|Starting|Preprocessing|Found)', 'once'))
            fprintf(fi, '%s,message,log,%s\n', name, strrep(l, ',', ';'));
        end
    end
    if failed
        fprintf(fi, '%s,error,dynare,%s\n', name, msg);
    end
    if isempty(M_) || ~isfield(M_, 'endo_names'), continue, end
    nm = cellstr(M_.endo_names); nx = cellstr(M_.exo_names);
    fprintf(fi, '%s,option,steadystate_nocheck,%d\n', name, options_.steadystate.nocheck);
    fprintf(fi, '%s,option,lik_init,%d\n%s,option,diffuse_filter,%d\n%s,option,kalman_algo,%d\n%s,option,first_obs,%d\n%s,option,nobs,%s\n', ...
        name, options_.lik_init, name, options_.diffuse_filter, name, options_.kalman_algo, name, options_.first_obs, name, strtrim(sprintf('%d ', options_.nobs)));
    if isfield(options_, 'varobs') && iscell(options_.varobs) && ~isempty(options_.varobs), fprintf(fi, '%s,option,varobs,%s\n', name, strjoin(options_.varobs, ' ')); end
    if isfield(oo_, 'steady_state') && ~isempty(oo_.steady_state)
        for i = 1:numel(nm), fx('row', fv, sprintf('%s,steady_state,%s', name, nm{i}), oo_.steady_state(i)); end
    end
    if isfield(oo_, 'dr') && isfield(oo_.dr, 'ghx')
        sv = oo_.dr.order_var(M_.nstatic + (1:M_.nspred));
        fprintf(fi, '%s,dr,state_variables,%s\n', name, strjoin(nm(sv)', ' '));
        for i = 1:numel(nm)
            fx('row', fv, sprintf('%s,ghx,%s', name, nm{i}), oo_.dr.ghx(oo_.dr.inv_order_var(i), :));
            fx('row', fv, sprintf('%s,ghu,%s', name, nm{i}), oo_.dr.ghu(oo_.dr.inv_order_var(i), :));
        end
        if isfield(oo_.dr, 'eigval'), fx('row', fv, sprintf('%s,eigval,abs', name), sort(abs(oo_.dr.eigval))); end
    end
    if ~isfield(oo_, 'SmoothedVariables'), fprintf(fi, '%s,absent,SmoothedVariables,\n', name); continue, end
    T = numel(oo_.SmoothedVariables.(nm{1}));
    fprintf(fi, '%s,size,SmoothedVariables,%d periods\n', name, T);
    for q = {'SmoothedVariables', 'UpdatedVariables', 'SmoothedShocks'}
        if ~isfield(oo_, q{1}), fprintf(fi, '%s,absent,%s,\n', name, q{1}); continue, end
        s = oo_.(q{1}); f = fieldnames(s);
        for i = 1:numel(f), fx('row', fv, sprintf('%s,%s,%s', name, q{1}, f{i}), s.(f{i})); end
    end
    sm = oo_.Smoother;
    fprintf(fi, '%s,field,Smoother,%s\n', name, strjoin(fieldnames(sm)', ' '));
    for q = {'Trend', 'Constant', 'Init_State'}
        if isfield(sm, q{1})
            f = fieldnames(sm.(q{1}));
            for i = 1:numel(f), fx('row', fv, sprintf('%s,Smoother.%s,%s', name, q{1}, f{i}), sm.(q{1}).(f{i})); end
        end
    end
    for q = {'TrendCoeffs', 'SteadyState', 'Init_State_Vector'}
        if isfield(sm, q{1}), fx('row', fv, sprintf('%s,Smoother.%s,all_endo_in_declaration_order', name, q{1}), sm.(q{1})); end
    end
end
fclose(fv); fclose(fi);
fprintf('make_fixtures: done\n');
