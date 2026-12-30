% MATLAB Dynare 7.2 reference fixtures for the rank condition (README.md): error 5 of dyn_first_order_solver.m. Run through
% run_matlab.sh, in a temporary folder, on the stock Dynare 7.2 files. No expected value is typed in.
%
% dyn_first_order_solver.m is copied into the temporary folder with one added line, which stores rcond(Z22) in a global variable.
%
% Output (OUT_DIR), rows model,point,quantity,name,value:
%   fixtures.csv  param: the parameters at the point (nkm, sw: the estimated ones, in the order of bayestopt_.name; rc_*: those of points.csv);
%                 rcond; stoch_simul_info, info2: resol's; ghx (<var>:<state>), ghu (<var>:<shock>) where the model has a solution;
%                 <filter>_<coupling>_info1, _info4, _fval, _rcond: the objective of the estimation (filter: pkf, ivf, linear)
%   messages.csv  model,point,command,message (stoch_simul; estimation from initial values where the rank condition fails)
stock = use_stock_dynare72();
outdir = getenv('OUT_DIR');
global M_ oo_ options_ estim_params_ bayestopt_ RC_RCOND
src = fileread(which('dyn_first_order_solver'));
anchor = '[minus_gx,rc] = linsolve(Z22,Z21);';
assert(numel(strfind(src, anchor)) == 1, 'anchor not found');
fid = fopen('dyn_first_order_solver.m', 'w');
fwrite(fid, strrep(src, anchor, [anchor newline 'global RC_RCOND; RC_RCOND = rc;']));
fclose(fid);
clear functions
rehash
assert(startsWith(which('dyn_first_order_solver'), pwd), 'the copy is not used');

points = readtable('points.csv', 'TextType', 'string', 'CommentStyle', '#');
fv = fopen(fullfile(outdir, 'fixtures.csv'), 'w');
fm = fopen(fullfile(outdir, 'messages.csv'), 'w');
fx('header', fv, 'The rank condition: model,point,quantity,name,value.', 'make_fixtures.m', stock);
fx('header', fm, 'Error messages: model,point,command,message.', 'make_fixtures.m', stock);
fprintf(fv, 'model,point,quantity,name,value\n');
fprintf(fm, 'model,point,command,message\n');
rng(20261230);

% data for rc_est.inc (any series will do: the run stops at the initial values)
fid = fopen(fullfile(outdir, 'rc_data.csv'), 'w');
fprintf(fid, 'y,z\n');
fprintf(fid, '%.6f,%.6f\n', [sqrt(0.8) + 0.05*randn(1, 40); 0.05*randn(1, 40)]);
fclose(fid);
copyfile(fullfile(outdir, 'rc_data.csv'), '.');

%% small models: stoch_simul
for model = ["rc_toy", "rc_scalar", "rc_nk"]
    fx('clear'); clear dyn_first_order_solver
    global M_ oo_ options_ RC_RCOND %#ok<REDEFGL>
    if model == "rc_scalar"
        dynare('rc_toy', '-DSCALAR=1', 'noclearall', 'nolog', 'nograph');
    else
        dynare(char(model), 'noclearall', 'nolog', 'nograph');
    end
    params0 = M_.params;
    options_.order = 1; options_.irf = 0; options_.nograph = true;
    for point = unique(points.point(points.model == model), 'stable')'
        M_.params = params0;
        for k = find(points.model == model & points.point == point)'
            M_.params(strcmp(M_.param_names, points.parameter(k))) = points.value(k);
            fprintf(fv, '%s,%s,param,%s,%.17g\n', model, point, points.parameter(k), points.value(k));
        end
        oo_.steady_state = evaluate_steady_state(oo_.steady_state, [oo_.exo_steady_state; oo_.exo_det_steady_state], M_, options_, true);
        RC_RCOND = NaN;
        message = '';
        try
            [~, oo] = stoch_simul(M_, options_, oo_, {});
        catch ME
            message = ME.message;
        end
        solution(fv, model, point);
        fprintf(fm, '%s,%s,stoch_simul,"%s"\n', model, point, message);
    end
end

%% estimation from initial values where the rank condition fails
fid = fopen('rc_estimation.mod', 'w');
fwrite(fid, [fileread('rc_toy.mod') newline fileread('rc_est.inc')]);
fclose(fid);
fx('clear');
message = '';
try
    dynare('rc_estimation', 'noclearall', 'nolog', 'nograph');
catch ME
    message = ME.message;
end
fprintf(fm, 'rc_toy,initial_values,estimation,"%s"\n', message);

%% NKM (OccBin, both filters) and Smets and Wouters (linear): the objective of the estimation
% the prior of the persistence of a shock is made wide enough for an explosive root (the same text in test_rank_condition.jl)
nkm = widened('NKM_common.inc', 'rhos,,,,BETA_PDF,0.8,0.1;', 'rhos,0.8,0,1.5,UNIFORM_PDF,,,0,1.5;');
sw = widened('sw2007_common.inc', 'crhoa,.9676 ,.01,.9999,BETA_PDF,0.5,0.20;', 'crhoa,.9676,.01,1.5,UNIFORM_PDF,,,0,1.5;');
sw = strrep(sw, 'crpi,1.7985,1.0,3,NORMAL_PDF,1.5,0.25;', 'crpi,1.7985,0.1,3,NORMAL_PDF,1.5,0.25;');
assert(contains(sw, 'crpi,1.7985,0.1,3'), 'crpi: text not found');
nkm_estimation = 'estimation(datafile=''nkm_data.csv'', nobs=120, first_obs=1, mode_compute=0, mh_replic=0, plot_priors=0, nograph);';
filters = {'nkm', 'pkf', nkm, ['occbin_setup(likelihood_piecewise_kalman_filter);' newline nkm_estimation];
           'nkm', 'ivf', nkm, ['occbin_setup(likelihood_inversion_filter);' newline nkm_estimation];
           'sw', 'linear', sw, 'estimation(datafile=''usmodel_data.csv'', first_obs=1, mode_compute=0, mh_replic=0, plot_priors=0, nograph, nodiagnostic);'};
% coupling: the explosive process depends on an endogenous variable, with this coefficient: rcond(Z22) is then small but not zero
couplings = {'0', '1e-13', '0.5'};
drawn = struct();
for f = 1:size(filters, 1), for c = 1:numel(couplings)
    [model, filter, text, commands] = deal(filters{f, :});
    coupling = couplings{c};
    if c > 1
        if strcmp(model, 'nkm')
            [old, new] = deal('rhos*s(-1)+sigs*epss', ['rhos*s(-1)+sigs*epss+' coupling '*(pigap-1)']);
        else
            [old, new] = deal('a = crhoa*a(-1)  + ea;', ['a = crhoa*a(-1)  + ea + ' coupling '*pinf;']);
        end
        assert(numel(strfind(text, old)) == 1, 'coupling: text not found');
        text = strrep(text, old, new);
    end
    text = [text newline commands]; %#ok<AGROW>
    name = sprintf('rcm_%s_%s_%d', model, filter, c);
    fid = fopen([name '.mod'], 'w');
    fwrite(fid, [text newline]);
    fclose(fid);
    fx('clear'); clear dyn_first_order_solver
    global M_ oo_ options_ estim_params_ bayestopt_ RC_RCOND %#ok<REDEFGL>
    dynare(name, 'noclearall', 'nolog', 'nograph');
    [dataset_, dataset_info] = makedataset(options_);
    options_ = select_qz_criterium_value(options_);
    [x_init, ~, ~, lb, ub] = set_prior(estim_params_, M_, options_);
    bounds = prior_bounds(bayestopt_, options_.prior_trunc);
    bounds.lb = max(bounds.lb, lb);
    bounds.ub = min(bounds.ub, ub);
    names = string(bayestopt_.name(:));
    if strcmp(model, 'nkm')
        base = bayestopt_.p1(:);
        base(names == "rhos") = 0.8;
        objective = @dsge_likelihood;
        if strcmp(filter, 'ivf'), objective = @occbin.IVF_posterior; end
        explosive = "rhos"; policy = "phipi";
    else
        base = x_init(:);
        objective = @dsge_likelihood;
        explosive = "crhoa"; policy = "crpi";
    end
    if ~isfield(drawn, model)
        X = {};
        for point = unique(points.point(points.model == model), 'stable')'
            x = base;
            for k = find(points.model == model & points.point == point)'
                x(names == points.parameter(k)) = points.value(k);
            end
            X(end+1, :) = {char(point), x}; %#ok<SAGROW>
        end
        % random points where the count of the explosive roots is right and the rank condition fails
        for k = 1:20
            x = base.*(0.95 + 0.1*rand(size(base)));
            x(names == explosive) = 1.01 + 0.4*rand;
            x(names == policy) = 0.3 + 0.5*rand;
            x = min(max(x, bounds.lb + 1e-4), bounds.ub - 1e-4);
            X(end+1, :) = {sprintf('random_%d', k), x}; %#ok<SAGROW>
        end
        drawn.(model) = X;
        for p = 1:size(X, 1)
            for i = 1:numel(names)
                fprintf(fv, '%s,%s,param,%s,%.17g\n', model, X{p, 1}, names(i), X{p, 2}(i));
            end
        end
    end
    X = drawn.(model);
    for p = 1:size(X, 1)
        % with a coupling, only points where the process is explosive and the number of explosive roots right
        if c > 1 && ~startsWith(X{p, 1}, {'no_rank', 'random'}), continue, end
        RC_RCOND = NaN;
        t0 = tic;
        [fval, info] = objective(X{p, 2}, dataset_, dataset_info, options_, M_, estim_params_, bayestopt_, bounds, ...
                                 oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
        info(end+1:4) = 0;
        rc = RC_RCOND;
        fprintf('%s %s %s %s: info %d, info(4) %g, fval %.10g, rcond %g (%.1f s)\n', model, filter, coupling, X{p, 1}, info(1), info(4), fval, rc, toc(t0));
        prefix = [model ',' X{p, 1} ',' filter '_' coupling];
        fprintf(fv, '%s_info1,,%d\n%s_info4,,%.17g\n%s_fval,,%.17g\n%s_rcond,,%.17g\n', prefix, info(1), prefix, info(4), prefix, fval, prefix, rc);
    end
end, end
fclose(fv);
fclose(fm);
fprintf('make_fixtures: done\n');

function text = widened(file, old, new)
    text = fileread(file);
    assert(numel(strfind(text, old)) == 1, '%s: text not found', file);
    text = strrep(text, old, new);
end

function solution(fv, model, point)
    global M_ oo_ options_ RC_RCOND
    o = options_;
    o.qz_criterium = 1 + 1e-6;   % stoch_simul.m
    [dr, info] = resol(0, M_, o, set_state_space(oo_.dr, M_), oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
    info(end+1:2) = 0;
    fprintf('%s %s: info %d %g, rcond %g\n', model, point, info(1), info(2), RC_RCOND);
    fprintf(fv, '%s,%s,rcond,,%.17g\n%s,%s,info1,,%d\n%s,%s,info2,,%.17g\n', model, point, RC_RCOND, model, point, info(1), model, point, info(2));
    if info(1), return, end
    for i = 1:M_.endo_nbr
        v = M_.endo_names{dr.order_var(i)};
        for j = 1:M_.nspred
            fprintf(fv, '%s,%s,ghx,%s:%s,%.17g\n', model, point, v, M_.endo_names{dr.order_var(M_.nstatic+j)}, dr.ghx(i, j));
        end
        for j = 1:M_.exo_nbr
            fprintf(fv, '%s,%s,ghu,%s:%s,%.17g\n', model, point, v, M_.exo_names{j}, dr.ghu(i, j));
        end
    end
end
