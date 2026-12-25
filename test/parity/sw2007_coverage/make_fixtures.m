% MATLAB Dynare 7.2 reference fixtures of parity/sw2007_coverage (README.md): Smets and Wouters (2007) with missing
% observations, the filter options, smoother2histval(outfile)/histval_file/forecast, smoother_redux and
% frequentist_smoother=false. Run through run_matlab.sh (ONLY=run1,run2 selects runs; the fixtures are then partial).
% Uses MATLAB Dynare 7.2 routines only; no expected value is typed in here.
%
% Output (OUT_DIR):
%   usmodel_data_missing.csv   input: usmodel_data.csv with NaN at fixed positions (below)
%   fixtures_values.csv        ragged rows, no header: run,object,name,v1,... (%.17g)
%   fixtures_info.csv          run,kind,name,value
%   matlab_sw_cov_hv.mat       the file smoother2histval(outfile = sw_cov_hv) wrote
addpath(pwd);
stock_status = use_stock_dynare72();
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR is not set');
dynare_ref = fileparts(fileparts(which('dynare')));
global M_ oo_ options_ estim_params_ bayestopt_ RICCATI_SWITCH
t_total = tic;

%% the data with missing observations (rows of the data file, by series name)
missing = {'dy', 1; 'pinfobs', [2 3]; 'robs', 5; 'dc', 100; 'dinve', 100; 'dy', 100; 'labobs', [100 101 102 103]; ...
           'dw', 100; 'pinfobs', 100; 'robs', 100; 'dw', 180; 'dc', 181; 'dinve', 181};
L = splitlines(strtrim(fileread('usmodel_data.csv')));
cols = strsplit(L{1}, ',');
for k = 1:size(missing, 1)
    j = find(strcmp(cols, missing{k, 1})); assert(isscalar(j));
    for row = missing{k, 2}
        c = strsplit(L{row + 1}, ','); c{j} = 'NaN'; L{row + 1} = strjoin(c, ',');
    end
end
for f = {fullfile(outdir, 'usmodel_data_missing.csv'), 'usmodel_data_missing.csv'}
    fid = fopen(f{1}, 'w'); fprintf(fid, '%s\n', L{:}); fclose(fid);
end

fv = fopen(fullfile(outdir, 'fixtures_values.csv'), 'w');
fi = fopen(fullfile(outdir, 'fixtures_info.csv'), 'w');
fx('header', fv, 'Smets and Wouters (2007) coverage fixtures, ragged rows without header: run,object,name,values.', 'make_fixtures.m', stock_status);
fx('header', fi, 'Information on the sw2007_coverage fixtures: run,kind,name,value.', 'make_fixtures.m', stock_status);
fprintf(fi, 'run,kind,name,value\n');
only = getenv('ONLY');
if ~isempty(only), only = strsplit(only, ','); end
wanted = @(name) isempty(only) || any(strcmp(name, only));
clean = @(s) strrep(strrep(strrep(s, newline, ' '), sprintf('\r'), ' '), ',', ';');

%% 1. the likelihood (dsge_likelihood as the objective of dynare_estimation_1.m), with the switch period
probe = fullfile(pwd, 'riccati_probe');
if ~exist(probe, 'dir'), mkdir(probe); end
make_probe(probe, dynare_ref, 'kalman_filter_ss', 'm');
make_probe(probe, dynare_ref, 'univariate_kalman_filter_ss', 'u');
% variant: name, kalman_algo, lik_init, use_univariate_filters_if_singularity_is_detected, presample, riccati_tol
MISS = {'ka0_rf', 0, 1, 1, 0, -1; 'ka0_r6', 0, 1, 1, 0, 1e-6; 'ka0_r3', 0, 1, 1, 0, 1e-3; 'ka0_r2', 0, 1, 1, 0, 1e-2; ...
        'ka2_rf', 2, 1, 1, 0, -1; 'ka2_r6', 2, 1, 1, 0, 1e-6; 'ka2_r3', 2, 1, 1, 0, 1e-3; 'ka2_r2', 2, 1, 1, 0, 1e-2; ...
        'li3_ka0_r6', 0, 3, 1, 0, 1e-6; 'li3_ka4_r2', 4, 3, 1, 0, 1e-2};
% the variants that ../likelihood_filters' sw_lf doesn't have (it has ka0, ka0_nouni, ka2, li3_ka0, li3_ka4, li2)
FULL = {'ka1_rf', 1, 1, 1, 0, -1; 'ka1_nouni_rf', 1, 1, 0, 0, -1; 'ka2_nouni_rf', 2, 1, 0, 0, -1; 'ka3_rf', 3, 1, 1, 0, -1; ...
        'ka4_rf', 4, 1, 1, 0, -1; 'ka2_pre4_rf', 2, 1, 1, 4, -1; 'ka0_pre4_rf', 0, 1, 1, 4, -1; 'li3_ka3_r6', 3, 3, 1, 0, 1e-6; ...
        'li3_ka0_nouni_r6', 0, 3, 0, 0, 1e-6; 'li3_ka3_pre4_r6', 3, 3, 1, 4, 1e-6; 'li3_ka4_pre4_r6', 4, 3, 1, 4, 1e-6; ...
        'li3_ka1_r6', 1, 3, 1, 0, 1e-6; 'li3_ka2_r6', 2, 3, 1, 0, 1e-6};
runs = {'sw_cov_lik_missing', MISS; 'sw_cov_lik', FULL};
for r = 1:size(runs, 1)
    name = runs{r, 1}; variants = runs{r, 2};
    if ~wanted(name), continue, end
    fx('clear');
    global M_ oo_ options_ estim_params_ bayestopt_ %#ok<REDEFGL>
    dynare(name, 'noclearall', 'nograph');
    pnames = bayestopt_.name;
    for i = 1:numel(pnames), fprintf(fi, '%s,parameter,%d,%s\n', name, i, pnames{i}); end
    m = load('usmodel_mode.mat');
    [x_init, ~, ~, ~, ~] = set_prior(estim_params_, M_, options_);
    points = {'mode', m.xparam1(:); 'prior_mean', bayestopt_.p1(:); 'initial_values', x_init(:)};
    for p = 1:size(points, 1), fx('row', fv, sprintf('%s,point,%s', name, points{p, 1}), points{p, 2}); end
    opts0 = options_;
    for v = 1:size(variants, 1)
        o = opts0;
        o.kalman_algo = variants{v, 2};
        o.lik_init = variants{v, 3};
        o.use_univariate_filters_if_singularity_is_detected = variants{v, 4};
        o.presample = variants{v, 5};
        o.riccati_tol = variants{v, 6};
        for p = 1:size(points, 1)
            tag = sprintf('%s/%s', variants{v, 1}, points{p, 1});
            try
                [fval, info, lprior, dlik] = eval_lik(points{p, 2}, M_, estim_params_, oo_, o, bayestopt_);
            catch ME
                fprintf(fi, '%s,error,%s,%s\n', name, tag, clean(ME.message));
                continue
            end
            % second pass with the probe: the first period of the steady-state filter
            RICCATI_SWITCH = {};
            addpath(probe, '-begin');
            assert(startsWith(which('kalman_filter_ss'), probe) && startsWith(which('univariate_kalman_filter_ss'), probe));
            [fval2, info2, ~, dlik2] = eval_lik(points{p, 2}, M_, estim_params_, oo_, o, bayestopt_);
            rmpath(probe);
            assert(isequaln(fval2, fval) && isequaln(info2, info) && isequaln(dlik2, dlik), 'the probe changed %s %s', name, tag);
            if isempty(RICCATI_SWITCH), sw = 'none'; else, sw = strjoin(RICCATI_SWITCH, ' '); end
            fprintf(fi, '%s,info,%s,%d\n', name, tag, info(1));
            fprintf(fi, '%s,switch,%s,%s\n', name, tag, sw);
            if info(1) == 0
                fx('row', fv, sprintf('%s,loglik,%s', name, tag), -fval - lprior);
                fx('row', fv, sprintf('%s,dlik,%s', name, tag), dlik(2:end));
            end
        end
    end
end

%% 2.-4. the estimation command (and what follows it)
SEL = {'dy', 'dc', 'dinve', 'labobs', 'pinfobs', 'dw', 'robs', 'y', 'c', 'inve', 'pinf', 'w', 'r', 'lab'};
OBS8 = {'dy', 'dc', 'dinve', 'labobs', 'pinfobs', 'dw', 'robs', 'y'};
FEW = {'y', 'dy', 'pinfobs', 'robs'};
% run, variables of SmoothedVariables, of Updated/Filtered/k-step, of the state uncertainty
cmd = {'sw_cov_missing', SEL, OBS8, SEL; 'sw_cov_missing_ka2', SEL, FEW, {}; 'sw_cov_missing_redux', 'all', 'static', 'all'; ...
       'sw_cov_ka1', OBS8, FEW, {}; 'sw_cov_ka2', OBS8, FEW, {}; 'sw_cov_ka2_pre4', OBS8, FEW, {}; ...
       'sw_cov_ka3', OBS8, FEW, {}; 'sw_cov_ka4', OBS8, FEW, {}; 'sw_cov_diffuse', OBS8, FEW, {}; ...
       'sw_cov_err_diffuse_ka1', {}, {}, {}; 'sw_cov_err_diffuse_ka2', {}, {}, {}; ...
       'sw_cov_err_li2_ka3', {}, {}, {}; 'sw_cov_err_li2_diffuse', {}, {}, {}; ...
       'sw_cov_redux', 'all', 'static', 'all'; 'sw_cov_nofreq', SEL, OBS8, {}; 'sw_cov_nofreq_fc', SEL, OBS8, {}; ...
       'sw_cov_s2h', SEL, FEW, {}; 'sw_cov_s2h_direct', SEL, FEW, {}};
for r = 1:size(cmd, 1)
    name = cmd{r, 1};
    if ~wanted(name), continue, end
    fx('clear');
    global M_ oo_ options_ estim_params_ bayestopt_ %#ok<REDEFGL>
    t0 = tic;
    try
        dynare(name, 'noclearall', 'nograph');
    catch ME
        fprintf(fi, '%s,error,dynare,%s\n', name, clean(ME.message));
        fprintf('%s: ERROR %s\n', name, ME.message);
        continue
    end
    fprintf('TIMING: %s %.1f s\n', name, toc(t0));
    for f = {'lik_init', 'kalman_algo', 'use_univariate_filters_if_singularity_is_detected', 'presample', 'riccati_tol'}
        fprintf(fi, '%s,option,%s,%.17g\n', name, f{1}, options_.(f{1}));
    end
    for f = {'SmoothedVariables', 'UpdatedVariables', 'FilteredVariables', 'SmoothedShocks', 'FilteredVariablesKStepAhead', 'Smoother', 'forecast'}
        fprintf(fi, '%s,present,%s,%d\n', name, f{1}, isfield(oo_, f{1}));
    end
    if isfield(oo_, 'MarginalDensity') && isfield(oo_.MarginalDensity, 'LaplaceApproximation')
        fx('row', fv, sprintf('%s,laplace,all', name), oo_.MarginalDensity.LaplaceApproximation);
    end
    nm = M_.endo_names;
    % 'all': every endogenous variable; 'static': the static variables (what smoother_redux reconstructs) and OBS8;
    % {}: none
    sets = cmd(r, 2:4);
    for q = 1:3
        if isequal(sets{q}, 'all'), sets{q} = nm; end
        if isequal(sets{q}, 'static')
            static = nm(oo_.dr.order_var(1:M_.nstatic));
            fprintf(fi, '%s,static,variables,%s\n', name, strjoin(static', ' '));
            sets{q} = union(static(:)', OBS8, 'stable');
        end
    end
    if isfield(oo_, 'SmoothedVariables')
        for f = {'SmoothedVariables', 'UpdatedVariables', 'FilteredVariables'}
            if ~isfield(oo_, f{1}), continue, end
            if strcmp(f{1}, 'SmoothedVariables'), names = sets{1}; else, names = sets{2}; end
            for i = 1:numel(names)
                fx('row', fv, sprintf('%s,%s,%s', name, f{1}, names{i}), oo_.(f{1}).(names{i}));
            end
        end
        fn = fieldnames(oo_.SmoothedShocks);
        for i = 1:numel(fn), fx('row', fv, sprintf('%s,SmoothedShocks,%s', name, fn{i}), oo_.SmoothedShocks.(fn{i})); end
        if isfield(oo_, 'FilteredVariablesKStepAhead')
            K = oo_.FilteredVariablesKStepAhead;   % (steps, endogenous in declaration order, periods)
            for s = 1:size(K, 1)
                for i = 1:numel(sets{2})
                    j = find(strcmp(nm, sets{2}{i}));
                    fx('row', fv, sprintf('%s,kstep%d,%s', name, options_.filter_step_ahead(s), sets{2}{i}), squeeze(K(s, j, :)));
                end
            end
        end
        if isfield(oo_, 'Smoother') && isfield(oo_.Smoother, 'State_uncertainty')
            U = oo_.Smoother.State_uncertainty;
            for i = 1:numel(sets{3})
                j = find(strcmp(nm, sets{3}{i}));
                fx('row', fv, sprintf('%s,State_uncertainty,%s', name, sets{3}{i}), squeeze(U(j, j, :)));
            end
        end
        % the log likelihood at the mode with the options the command left
        m = load('usmodel_mode.mat');
        [fval, info, lprior] = eval_lik(m.xparam1(:), M_, estim_params_, oo_, options_, bayestopt_);
        fprintf(fi, '%s,info,mode,%d\n', name, info(1));
        fx('row', fv, sprintf('%s,loglik,mode', name), -fval - lprior);
    end
    if startsWith(name, 'sw_cov_s2h')
        fprintf(fi, '%s,size,endo_nbr,%d\n%s,size,orig_endo_nbr,%d\n%s,size,maximum_lag,%d\n', name, M_.endo_nbr, name, M_.orig_endo_nbr, name, M_.maximum_lag);
        for i = 1:M_.endo_nbr, fx('row', fv, sprintf('%s,endo_histval,%s', name, nm{i}), M_.endo_histval(i, :)); end
        for i = 1:M_.exo_nbr, fx('row', fv, sprintf('%s,exo_histval,%s', name, M_.exo_names{i}), M_.exo_histval(i, :)); end
        F = oo_.forecast; mom = fieldnames(F);
        for a = 1:numel(mom)
            vn = fieldnames(F.(mom{a}));
            for b = 1:numel(vn)
                fx('row', fv, sprintf('%s,forecast.%s,%s', name, mom{a}, vn{b}), F.(mom{a}).(vn{b}));
            end
            fprintf(fi, '%s,forecast_vars,%s,%s\n', name, mom{a}, strjoin(vn', ' '));
        end
    end
    if strcmp(name, 'sw_cov_s2h')
        d = load('sw_cov_hv.mat');
        copyfile('sw_cov_hv.mat', fullfile(outdir, 'matlab_sw_cov_hv.mat'));
        fprintf(fi, '%s,file_INIT__,sw_cov_hv,%s\n', name, d.INIT__);
        fprintf(fi, '%s,file_size,sw_cov_hv,%dx%d\n', name, size(d.DATA__, 1), size(d.DATA__, 2));
        for i = 1:numel(d.NAMES__), fx('row', fv, sprintf('%s,file,%s', name, d.NAMES__{i}), d.DATA__(:, i)); end
    end
end
fclose(fv); fclose(fi);
fprintf('TIMING: total %.1f s\n', toc(t_total));
fprintf('make_fixtures: done\n');

function [fval, info, lprior, dlik] = eval_lik(x, M_, estim_params_, oo_, options_, bayestopt_)
% dsge_likelihood at x as the objective of dynare_estimation_1.m (as ../likelihood_filters/make_fixtures.m)
[dataset_, dataset_info] = makedataset(options_);
options_ = select_qz_criterium_value(options_);
[~, ~, ~, lb, ub] = set_prior(estim_params_, M_, options_);
bounds = prior_bounds(bayestopt_, options_.prior_trunc);
bounds.lb = max(bounds.lb, lb);
bounds.ub = min(bounds.ub, ub);
[fval, info, ~, dlik] = dsge_likelihood(x, dataset_, dataset_info, options_, M_, estim_params_, bayestopt_, bounds, ...
                                        oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
lprior = priordens(x, bayestopt_.pshape, bayestopt_.p6, bayestopt_.p7, bayestopt_.p3, bayestopt_.p4);
end

function make_probe(probe, dynare_ref, fname, letter)
% a copy of the installed <fname>.m renamed <fname>_orig and a wrapper <fname>.m that records its second argument
% (start) in the global RICCATI_SWITCH (as ../likelihood_filters/make_fixtures_riccati.m)
src = fileread(fullfile(dynare_ref, 'matlab', 'kalman', 'likelihood', [fname '.m']));
decl = regexp(src, ['function[^\n]*=\s*' fname '\('], 'match', 'once');
assert(~isempty(decl), 'no declaration of %s found', fname);
fid = fopen(fullfile(probe, [fname '_orig.m']), 'w');
fwrite(fid, strrep(src, decl, strrep(decl, [fname '('], [fname '_orig('])));
fclose(fid);
fid = fopen(fullfile(probe, [fname '.m']), 'w');
fprintf(fid, 'function varargout = %s(varargin)\n', fname);
fprintf(fid, 'global RICCATI_SWITCH\n');
fprintf(fid, 'RICCATI_SWITCH{end+1} = sprintf(''%s%%d'', varargin{2});\n', letter);
fprintf(fid, '[varargout{1:nargout}] = %s_orig(varargin{:});\n', fname);
fprintf(fid, 'end\n');
fclose(fid);
end
