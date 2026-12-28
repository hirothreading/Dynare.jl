% Fixtures of test/parity/heteroskedastic (README.md): the block heteroskedastic_shocks and the option
% heteroskedastic_filter of MATLAB Dynare 7.2. Run it through run_matlab.sh. Uses MATLAB Dynare 7.2 routines only;
% no expected value is typed in here.
%
% Each line of cases.txt is a model file: the include files, the statements, and the commands. After its commands:
%   - the likelihood variants (V1 to IVF below: kalman_algo, lik_init, use_univariate_filters_if_singularity_is_detected,
%     presample), at the starting point of the estimation and at the prior mean: dsge_likelihood (occbin.IVF_posterior with
%     the inversion filter) as the objective of dynare_estimation_1.m, with the state that the command left in M_;
%     With the piecewise Kalman filter and lik_init = 2, also how far each number moves when all parameters are perturbed by
%     1e-13 (rows loglik_move and dlik_move: the criterion of ../measured_noise.jl, as ../occbin_filter_options);
%   - the results of the smoother (oo_) of the last command, for the variables of VARS, and of the forecast; after a mode
%     search, the mode only.
% Output (OUT_DIR):
%   fixtures_values.csv   ragged rows without header: run,object,name,v1,... (%.17g)
%   fixtures_info.csv     run,kind,name,value: the parameter names, info(1) of each evaluation, the errors
% ONLY=run1,run2: these runs only (the files are then partial).
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
addpath(pwd);
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR is not set');
global M_ oo_ options_ estim_params_ bayestopt_

COMMON = 'mode_compute=0, mh_replic=0, plot_priors=0, nograph, nodiagnostic, ';
% name, kalman_algo, lik_init, use_univariate_filters_if_singularity_is_detected, presample
V1 = {'ka0', 0, 1, 1, 0; 'ka0_nouni', 0, 1, 0, 0; 'ka1', 1, 1, 1, 0; 'ka2', 2, 1, 1, 0; 'ka0_pre4', 0, 1, 1, 4; ...
      'ka2_pre4', 2, 1, 1, 4; 'li2_ka0', 0, 2, 1, 0; 'li2_ka2', 2, 2, 1, 0; 'li3_ka3', 3, 3, 1, 0; 'li3_ka4', 4, 3, 1, 0; ...
      'li4_ka0', 0, 4, 1, 0; 'li5_ka0', 0, 5, 1, 0};
V3 = {'li3_ka0', 0, 3, 1, 0; 'li3_ka0_nouni', 0, 3, 0, 0; 'li3_ka3', 3, 3, 1, 0; 'li3_ka4', 4, 3, 1, 0; ...
      'li3_ka3_pre1', 3, 3, 1, 1; 'li3_ka4_pre3', 4, 3, 1, 3};
VO = {'ka0', 0, 1, 1, 0; 'ka0_pre4', 0, 1, 1, 4; 'li2_ka0', 0, 2, 1, 0; 'li3_ka0', 0, 3, 1, 0; 'li4_ka0', 0, 4, 1, 0; 'li5_ka0', 0, 5, 1, 0};
VR = {'li2_ka0', 0, 2, 1, 0; 'li3_ka0', 0, 3, 1, 0; 'li3_ka0_pre2', 0, 3, 1, 2};
V2 = {'ka0', 0, 1, 1, 0; 'ka2', 2, 1, 1, 0};
IVF = {'ka0', 0, 1, 1, 0};
VARS = {'y', 'dy', 'robs', 'kp', 'epinfma', 'm', 'k', 'gy_obs', 'ypot', 'ygap', 'infl', 'inom', 'inomnot', 'pi', 'zrw', 's', 'gp_obs'};

% runs at the calibration of Smets and Wouters (2007): the movement of their results is measured (rows <object>_move)
CALIBRATED = {'cs_sw', 'sd_sw', 'sd_sw_option'};

fid = fopen('cases.txt', 'r'); cases = textscan(fid, '%s', 'Delimiter', '\n', 'Whitespace', ''); fclose(fid);
cases = cases{1}; cases = cases(~cellfun(@(l) isempty(strtrim(l)) || l(1) == '#', cases));
only = getenv('ONLY');
fv = fopen(fullfile(outdir, 'fixtures_values.csv'), 'w');
fi = fopen(fullfile(outdir, 'fixtures_info.csv'), 'w');
fx('header', fv, 'heteroskedastic_shocks and heteroskedastic_filter, ragged rows without header: run,object,name,values.', 'make_fixtures.m', stock_status);
fx('header', fi, 'Information on the heteroskedastic fixtures: run,kind,name,value.', 'make_fixtures.m', stock_status);
fprintf(fi, 'run,kind,name,value\n');
for ic = 1:numel(cases)
    f = strtrim(strsplit(cases{ic}, ' | '));
    assert(numel(f) == 5, 'cases.txt: five fields expected: %s', cases{ic});
    name = f{1};
    if ~isempty(only) && ~ismember(name, strsplit(only, ',')), continue, end
    write_mod(name, f, COMMON, '');
    fx('clear');
    clear functions; %#ok<CLFUNC> the OccBin routines keep persistent variables of the size of the last model
    global M_ oo_ options_ estim_params_ bayestopt_ %#ok<REDEFGL>
    fprintf('CASE %s\n', name);
    try
        dynare(name, 'noclearall', 'nograph');
    catch ME
        fprintf(fi, '%s,error,dynare,%s\n', name, clean(ME.message));
        fprintf('CASE %s: ERROR %s\n', name, ME.message);
        continue
    end
    % the likelihood
    if ~strcmp(f{3}, '-')
        variants = eval(f{3});
        pnames = bayestopt_.name;
        for i = 1:numel(pnames), fprintf(fi, '%s,parameter,%d,%s\n', name, i, pnames{i}); end
        x0 = NaN(numel(pnames), 1);
        [dataset_, dataset_info, xparam1] = estimation_start(M_, options_, oo_, estim_params_, bayestopt_);
        x0(:) = xparam1;
        points = {'start', x0; 'prior_mean', bayestopt_.p1};
        if isequal(x0, bayestopt_.p1)    % no initial values in the file: a point 0.3 prior standard deviations away
            sd = bayestopt_.p2; sd(~isfinite(sd)) = bayestopt_.p1(~isfinite(sd));
            points(2, :) = {'shifted', bayestopt_.p1 + 0.3 * sd .* (-1) .^ (1:numel(pnames))'};
        end
        for p = 1:2, fx('row', fv, sprintf('%s,point,%s', name, points{p, 1}), points{p, 2}); end
        for v = 1:size(variants, 1)
            o = options_;
            o.kalman_algo = variants{v, 2};
            o.lik_init = variants{v, 3};
            o.use_univariate_filters_if_singularity_is_detected = variants{v, 4};
            o.presample = variants{v, 5};
            for p = 1:2
                tag = sprintf('%s/%s', variants{v, 1}, points{p, 1});
                try
                    [fval, info, lprior, dlik] = eval_lik(points{p, 2}, dataset_, dataset_info, M_, estim_params_, oo_, o, bayestopt_, strcmp(f{3}, 'IVF'));
                catch ME
                    fprintf(fi, '%s,likelihood_error,%s,%s\n', name, tag, clean(ME.message));
                    continue
                end
                fprintf(fi, '%s,info,%s,%d\n', name, tag, info(1));
                if info(1) == 0
                    fx('row', fv, sprintf('%s,loglik,%s', name, tag), -fval - lprior);
                    if p == 1 || variants{v, 2} ~= 2 && variants{v, 2} ~= 4   % (long with the univariate filters)
                        fx('row', fv, sprintf('%s,dlik,%s', name, tag), dlik);
                    end
                    if ismember(f{3}, {'VO', 'VR'}) && variants{v, 3} == 2
                        [move, dmove] = noise(points{p, 2}, -fval - lprior, dlik, dataset_, dataset_info, M_, estim_params_, oo_, o, bayestopt_);
                        fx('row', fv, sprintf('%s,loglik_move,%s', name, tag), move);
                        fx('row', fv, sprintf('%s,dlik_move,%s', name, tag), dmove);
                    end
                end
            end
        end
    end
    % a mode search: the mode and the log posterior kernel there, and nothing else
    if startsWith(name, 'mode_')
        for i = 1:numel(bayestopt_.name), fprintf(fi, '%s,parameter,%d,%s\n', name, i, bayestopt_.name{i}); end
        fx('row', fv, sprintf('%s,mode,x', name), oo_.posterior.optimization.mode);
        fx('row', fv, sprintf('%s,mode,log_density', name), oo_.posterior.optimization.log_density);
        fprintf(fi, '%s,done,nobs,%d\n', name, options_.nobs);
        continue
    end
    % the smoother
    rows = result_rows(M_, oo_, options_, VARS);
    for i = 1:size(rows, 1), fx('row', fv, sprintf('%s,%s', name, rows{i, 1}), rows{i, 2}); end
    nobs = options_.nobs;
    if isfield(oo_, 'occbin') && isfield(oo_.occbin, 'smoother') && isfield(oo_.occbin.smoother, 'error_flag')
        fprintf(fi, '%s,occbin,error_flag,%d\n', name, oo_.occbin.smoother.error_flag(1));
    end
    fprintf(fi, '%s,done,nobs,%d\n', name, nobs);
    if ismember(name, CALIBRATED)
        % how far these numbers move in 4 runs with every parameter p replaced by p*(1 + 1e-13*s), s = +-1, before the commands
        move = cellfun(@(v) zeros(size(v)), rows(:, 2), 'UniformOutput', false);
        S = 2 * (rand(RandStream('mt19937ar', 'Seed', 20261222), numel(M_.params), 4) > 0.5) - 1;
        save('het_signs.mat', 'S');
        for k = 1:4
            nudged = sprintf('%s_move%d', name, k);
            write_mod(nudged, f, COMMON, sprintf('het_nudge = load(''het_signs.mat''); M_.params = M_.params .* (1 + 1e-13 * het_nudge.S(:, %d));', k));
            fx('clear');
            global M_ oo_ options_ estim_params_ bayestopt_ %#ok<REDEFGL>
            dynare(nudged, 'noclearall', 'nograph');
            q = result_rows(M_, oo_, options_, VARS);
            assert(isequal(q(:, 1), rows(:, 1)), 'the nudged run has other results');
            move = cellfun(@(a, b, c) max(a, abs(b - c), 'includenan'), move, q(:, 2), rows(:, 2), 'UniformOutput', false);
        end
        for i = 1:size(rows, 1)
            o = strsplit(rows{i, 1}, ',');
            fx('row', fv, sprintf('%s,%s_move,%s', name, o{1}, o{2}), move{i});
        end
    end
end
fclose(fv); fclose(fi);
fprintf('make_fixtures: done\n');

function write_mod(name, f, common, line)
% the .mod file of a line of cases.txt; `line`: a MATLAB statement before the commands
fid = fopen([name '.mod'], 'w');
for inc = strsplit(f{2}, ' '), fprintf(fid, '@#include "%s"\n', inc{1}); end
fprintf(fid, '%s\n', f{4});
if ~isempty(line), fprintf(fid, '%s\n', line); end
fprintf(fid, '%s\n', regexprep(f{5}, 'est\{([^}]*)\}', ['estimation(' common 'consider_all_endogenous, $1);']));
fclose(fid);
end

function rows = result_rows(M_, oo_, options_, VARS)
% the results of the smoother and of the forecast: {'object,name', values}
rows = cell(0, 2);
nm = cellstr(M_.endo_names);
pick = nm(ismember(nm, VARS));
for q = {'SmoothedVariables', 'UpdatedVariables', 'FilteredVariables', 'SmoothedMeasurementErrors', 'SmoothedShocks'}
    if ~isfield(oo_, q{1}), continue, end
    s = oo_.(q{1}); names = fieldnames(s);
    if ~ismember(q{1}, {'SmoothedShocks', 'SmoothedMeasurementErrors'}), names = intersect(pick, names, 'stable'); end
    for i = 1:numel(names), rows = add(rows, sprintf('%s,%s', q{1}, names{i}), s.(names{i})); end
end
if isfield(oo_, 'forecast')
    for q = {'Mean', 'HPDinf', 'HPDsup'}
        if ~isfield(oo_.forecast, q{1}), continue, end
        s = oo_.forecast.(q{1}); names = intersect(pick, fieldnames(s), 'stable');
        for i = 1:numel(names), rows = add(rows, sprintf('forecast.%s,%s', q{1}, names{i}), s.(names{i})); end
    end
end
steps = options_.filter_step_ahead;
idx = @(v) find(strcmp(v, nm), 1);
for i = 1:numel(pick)
    j = idx(pick{i});
    if isfield(oo_, 'FilteredVariablesKStepAhead')
        for k = 1:numel(steps)
            rows = add(rows, sprintf('KStep.%d,%s', steps(k), pick{i}), oo_.FilteredVariablesKStepAhead(k, j, :));
        end
    end
    if isfield(oo_, 'FilteredVariablesKStepAheadVariances')
        for k = 1:numel(steps)
            rows = add(rows, sprintf('KStepVariances.%d,%s', steps(k), pick{i}), oo_.FilteredVariablesKStepAheadVariances(k, j, j, :));
        end
    end
    if isfield(oo_, 'Smoother') && isfield(oo_.Smoother, 'Variance')
        rows = add(rows, sprintf('Variance,%s', pick{i}), oo_.Smoother.Variance(j, j, :));
    end
    if isfield(oo_, 'Smoother') && isfield(oo_.Smoother, 'State_uncertainty')
        rows = add(rows, sprintf('State_uncertainty,%s', pick{i}), oo_.Smoother.State_uncertainty(j, j, :));
    end
end
if isfield(oo_, 'FilteredVariablesShockDecomposition')
    j = idx(M_.endo_names{options_.varobs_id(1)});
    for k = 1:numel(steps)
        for s = 1:M_.exo_nbr
            rows = add(rows, sprintf('Decomposition.%d,%s', steps(k), M_.exo_names{s}), oo_.FilteredVariablesShockDecomposition(k, j, s, :));
        end
    end
end
if isfield(oo_, 'shock_decomposition')
    for v = {'dy', 'robs'}
        for s = 1:size(oo_.shock_decomposition, 2)
            rows = add(rows, sprintf('shock_decomposition.%s,%d', v{1}, s), oo_.shock_decomposition(idx(v{1}), s, :));
        end
    end
end
end

function rows = add(rows, key, v)
rows(end+1, :) = {key, v(:)'};
end

function [dataset_, dataset_info, xparam1] = estimation_start(M_, options_, oo_, estim_params_, bayestopt_)
% the dataset and the starting point of the estimation command (dynare_estimation_init.m)
[dataset_, dataset_info, xparam1] = dynare_estimation_init({}, M_.fname, [], M_, options_, oo_, estim_params_, bayestopt_);
end

function [fval, info, lprior, dlik] = eval_lik(x, dataset_, dataset_info, M_, estim_params_, oo_, options_, bayestopt_, ivf)
% the objective of dynare_estimation_1.m at x (as ../likelihood_filters/make_fixtures.m); dlik: minus the log density of each
% period after the presample (of each observation with the univariate filters)
options_ = select_qz_criterium_value(options_);
[~, ~, ~, lb, ub] = set_prior(estim_params_, M_, options_);
bounds = prior_bounds(bayestopt_, options_.prior_trunc);
bounds.lb = max(bounds.lb, lb);
bounds.ub = min(bounds.ub, ub);
if ivf
    [fval, info] = occbin.IVF_posterior(x, dataset_, dataset_info, options_, M_, estim_params_, bayestopt_, bounds, ...
                                        oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
    dlik = [];
else
    [fval, info, ~, dlik] = dsge_likelihood(x, dataset_, dataset_info, options_, M_, estim_params_, bayestopt_, bounds, ...
                                            oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
    if info(1) == 0, dlik = dlik(2:end); end
end
lprior = priordens(x, bayestopt_.pshape, bayestopt_.p6, bayestopt_.p7, bayestopt_.p3, bayestopt_.p4);
end

function [move, dmove] = noise(x, loglik, dlik, dataset_, dataset_info, M_, estim_params_, oo_, options_, bayestopt_)
% the largest movement of the log likelihood and of its terms in 4 runs with every parameter p (M_.params and x) replaced
% by p*(1 + 1e-13*s), s = +-1 (1e-13*s for p = 0), signs drawn once from a fixed seed (../occbin_filter_options/make_fixtures.m)
stream = RandStream('mt19937ar', 'Seed', 20261222);
np = numel(M_.params);
S = 2 * (rand(stream, np + numel(x), 4) > 0.5) - 1;
perturb = @(v, s) (v ~= 0) .* v .* (1 + 1e-13 * s) + (v == 0) .* (1e-13 * s);
delta = NaN(1, 4); ddelta = NaN(numel(dlik), 4);
for k = 1:4
    Mk = M_; Mk.params = perturb(M_.params, S(1:np, k));
    xk = perturb(x(:), S(np+1:end, k));
    [fval, info, lprior, d] = eval_lik(xk, dataset_, dataset_info, Mk, estim_params_, oo_, options_, bayestopt_, false);
    if info(1) ~= 0, continue, end
    delta(k) = -fval - lprior - loglik;
    ddelta(:, k) = d(:) - dlik(:);
end
move = max(abs(delta), [], 'includenan');
dmove = max(abs(ddelta), [], 2, 'includenan');
end

function s = clean(s)
s = strtrim(strrep(strrep(s, newline, ' '), ',', ';'));
end
