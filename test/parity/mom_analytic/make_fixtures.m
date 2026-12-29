% Fixtures of the parity test of analytic_standard_errors and analytic_jacobian (README.md). Run it through run_matlab.sh. Uses MATLAB Dynare 7.2 routines only; no
% expected value is typed in here. Dynare's files run as they are, but for optimization/penalty_objective_function.m: a copy in the (temporary) current folder also records
% each evaluation of the objective by csminwel, with its gradient.
%
% Files, for each case (the name of its .mod file; ONLY=case1,case2 for some). The parameters are in MATLAB's order, matrices column by column:
% - fixtures_<case>.csv: starting values, bounds, data, weighting matrix, estimates, the derivatives of the moments there (jacobian), standard errors (also with other
%   weighting matrices: std_<kind>), J test, moments;
% - points_<case>.csv: the objective, the moments, their derivatives and the gradient at fixed points, with and without prefilter;
% - trace_<case>.csv: the evaluations of csminwel, in order, with the sum of the elements of Sw, which tells the stages apart, and the gradient;
% - table_<case>.txt: the comparison table.
% For nkm_gmm, whose steady_state_model block sets a parameter that isn't estimated, the derivatives and the standard errors also with analytic_derivation_mode = -2
% (*_mode2): run.m stays in mode 0, which holds that parameter constant. options_.dynatol, which options_mom_ lacks, is passed for them.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
outdir = getenv('OUT_DIR');
only = strsplit(getenv('ONLY'), ',');
dynare_config();
record_optimizer(fileparts(which('dynare')));
global TRACE
for c = {'ansch_stages', 'ansch_prior', 'sw_gmm', 'nkm_gmm', 'rbc_gmm'}
    if ~isempty(only{1}) && ~ismember(c{1}, only), continue; end
    assert(startsWith(which('penalty_objective_function'), pwd), 'the copy of penalty_objective_function is not used');
    fx('clear');
    TRACE = [];
    dynare(c{1}, 'noclearall', 'nograph');
    write_case(c{1}, outdir, stock_status, evalin('base', 'estim_params_'), evalin('base', 'M_'), evalin('base', 'options_'));
    fprintf('make_fixtures: case %s written\n', c{1});
end
fprintf('make_fixtures: done\n');

%% local functions
function write_case(name, outdir, status, raw_estim_params, raw_M, options_)
global TRACE
S = load(fullfile(name, 'method_of_moments', [name '_mom_results.mat']));
[oo, o, M, ep, b] = deal(S.oo_, S.options_mom_, S.M_, S.estim_params_, S.bayestopt_);
names = b.name;
% the starting values and the bounds, by the lines of +mom/run.m
[x0, ~, ~, lb, ub] = set_prior(raw_estim_params, raw_M, o);
if o.use_calibration_initialization
    x0 = do_parameter_initialization(ep, get_all_parameters(ep, raw_M), x0);   % (these cases don't search: M_ keeps the calibration)
end
B.lb = lb;
B.ub = ub;
if any(b.pshape > 0)
    B = prior_bounds(b, o.prior_trunc);
    B.lb = max(B.lb, lb);
    B.ub = min(B.ub, ub);
end
B = mom.set_correct_bounds_for_stderr_corr(ep, B);
mode = estimates(oo.mom.gmm_mode, names, M);
W = oo.mom.weighting_info;
o.mom.vector_output = false;
f = @(x, d, W, options) evaluate(x, d, W, options, M, ep, b, B, oo);
fid = open_csv(outdir, ['fixtures_' name '.csv'], ['GMM with analytic derivatives, case ' name], status);
fprintf(fid, 'quantity,index,name,value\n');
put(fid, 'x0', x0, names);
put(fid, 'lb', B.lb, names);
put(fid, 'ub', B.ub, names);
put(fid, 'nobs', o.nobs);
put(fid, 'data_moments', oo.mom.data_moments);
put(fid, 'Sw', W.Sw);
put(fid, 'Woptflag', W.Woptflag);
put(fid, 'mode', mode, names);
put(fid, 'std', estimates(oo.mom.gmm_std_at_mode, names, M), names);
put(fid, 'Q', oo.mom.Q);
put(fid, 'model_moments', oo.mom.model_moments);
put(fid, 'J_test', [oo.mom.J_test.j_stat oo.mom.J_test.degrees_freedom oo.mom.J_test.p_val]);
r = f(mode, oo.mom.data_moments, W, o);
put(fid, 'fval', r.fval);
put(fid, 'gradient', r.gradient, names);
put(fid, 'jacobian', r.jacobian);
n = numel(oo.mom.data_moments);
% the weighting matrices of the other kinds, at the moments of the model
Wm = mom.optimal_weighting_matrix(oo.mom.m_data, oo.mom.model_moments, o.mom.bartlett_kernel_lag);
kinds = {'identity', eye(n), false; 'diagonal', diag(diag(Wm)), false; 'optimal', Wm, true; 'file', diag(1:n) + 0.5, false};
for k = 1:size(kinds, 1)
    [s, V] = errors_at(mode, r.jacobian, struct('Sw', chol(kinds{k, 2}), 'Woptflag', kinds{k, 3}), o, M, ep, b, B, oo);
    put(fid, ['Sw_' kinds{k, 1}], chol(kinds{k, 2}));
    put(fid, ['std_' kinds{k, 1}], s, names);
end
[s, V] = errors_at(mode, r.jacobian, W, o, M, ep, b, B, oo);
put(fid, 'std_direct', s, names);
put(fid, 'covariance', V);
if strcmp(name, 'nkm_gmm')
    p = o;
    p.analytic_derivation_mode = -2;
    p.dynatol = options_.dynatol;
    r2 = f(mode, oo.mom.data_moments, W, p);
    put(fid, 'jacobian_mode2', r2.jacobian);
    put(fid, 'gradient_mode2', r2.gradient, names);
    s = errors_at(mode, r2.jacobian, W, p, M, ep, b, B, oo);
    put(fid, 'std_mode2', s, names);
end
% the standard errors by finite differences (standard_errors.m without the option)
p = o;
p.mom.analytic_standard_errors = false;
put(fid, 'std_numerical', errors_at(mode, [], W, p, M, ep, b, B, oo), names);
fclose(fid);
fid = open_csv(outdir, ['table_' name '.txt'], ['the table of display_comparison_moments_irfs.m, case ' name], status);
fprintf(fid, '%s', evalc('mom.display_comparison_moments_irfs(M, o, oo.mom.data_moments, oo.mom.model_moments);'));
fclose(fid);
if ~isempty(TRACE)
    fid = open_csv(outdir, ['trace_' name '.csv'], ['the evaluations of the objective by csminwel, in order, case ' name], status);
    labels = strrep(names', ', ', ' ');
    fprintf(fid, '%s,fval,info1,info4,sum_Sw,%s\n', strjoin(labels, ','), strjoin(strcat('d', {' '}, labels), ','));
    fprintf(fid, [strjoin(repmat({'%.17g'}, 1, 2*numel(names) + 4), ',') '\n'], TRACE');
    fclose(fid);
end
fid = open_csv(outdir, ['points_' name '.csv'], ['the objective of GMM and its derivatives at fixed points, case ' name], status);
fprintf(fid, 'point,variant,quantity,index,value\n');
points = fixed_points(x0, mode, B, names);
for prefilter = [0 1]
    p = o;
    p.prefilter = prefilter;
    if strcmp(name, 'nkm_gmm'), p.analytic_derivation_mode = -2; p.dynatol = options_.dynatol; end
    data_moments = data_side(p, M, oo);
    variant = sprintf('prefilter%d', prefilter);
    for i = 1:n, fprintf(fid, 'data,%s,data_moments,%d,%.17g\n', variant, i, data_moments(i)); end
    for j = 1:size(points, 1)
        r = f(points{j, 2}, data_moments, W, p);
        r.x = points{j, 2};
        for q = {'x', 'fval', 'info1', 'moments', 'gradient', 'jacobian'}
            v = r.(q{1});
            for k = 1:numel(v), fprintf(fid, '%s,%s,%s,%d,%.17g\n', points{j, 1}, variant, q{1}, k, v(k)); end
        end
    end
end
fclose(fid);
end

function [s, V] = errors_at(x, D, W, o, M, ep, b, B, oo) %#ok<INUSD>
% mom.standard_errors at x with the derivatives D
[~, s, V] = evalc(['mom.standard_errors(x, @mom.objective_function, oo.mom.model_moments, D, oo.mom.m_data, oo.mom.data_moments, W, o, M, ep, b, B, ' ...
                   'oo.dr, oo.steady_state, oo.exo_steady_state, oo.exo_det_steady_state)']);
end

function r = evaluate(x, data_moments, W, o, M, ep, b, B, oo)
% the objective with its derivatives, as csminwel with analytic_jacobian and run.m with analytic_standard_errors ask for them
o.mom.compute_derivs = true;
o.mom.analytic_jacobian = true;
[fval, info, ~, df, ~, Q, moments, D] = mom.objective_function(x, data_moments, W, o, M, ep, b, B, oo.dr, oo.steady_state, oo.exo_steady_state, oo.exo_det_steady_state);
r = struct('fval', fval, 'info1', info(1), 'Q', Q, 'moments', moments, 'gradient', df, 'jacobian', D);
end

function record_optimizer(root)
% objective_function(x, data_moments, weighting_info, ...): varargin{2} is weighting_info; arg1 is the gradient
original = fullfile(root, 'optimization', 'penalty_objective_function.m');
src = fileread(original);
anchor = sprintf('if info(1)\n    fval = base_penalty + info(4);\nend');
assert(numel(strfind(src, anchor)) == 1, 'anchor not found once in %s', original);
fid = fopen('penalty_objective_function.m', 'w');
fwrite(fid, strrep(src, anchor, sprintf(['%s\nglobal TRACE; info4_ = 0; if numel(info) >= 4, info4_ = info(4); end\n' ...
                                         'TRACE(end+1, :) = [x(:)'' fval info(1) info4_ sum(varargin{2}.Sw(:)) arg1(:)''];\n'], anchor)));
fclose(fid);
clear functions
rehash
end

function [data_moments, m_data] = data_side(o, M, oo)
% the lines of +mom/run.m
o.nobs = o.nobs(1);
[dataset_, info] = makedataset(o);
first = cellfun(@(x) sum(abs(x)) == 1, M.matched_moments(:, 3));
n = size(M.matched_moments, 1);
data_moments = NaN(n, 1);
m_data = NaN(dataset_.nobs, n);
[data_moments(first), m_data(:, first)] = mom.get_data_moments(info.rawdata, o.mom.obs_var, oo.dr.inv_order_var, M.matched_moments(first, :));
[data_moments(~first), m_data(:, ~first)] = mom.get_data_moments(get_filtered_time_series(dataset_.data, zeros(1, dataset_.vobs), o), o.mom.obs_var, ...
                                                                 oo.dr.inv_order_var, M.matched_moments(~first, :));
end

function x = estimates(s, names, M)
% the vector of the estimated parameters from the fields of display_estimation_results_table.m
x = zeros(numel(names), 1);
for k = 1:numel(names)
    n = names{k};
    if startsWith(n, 'stderr ')
        n = n(8:end);
        if ismember(n, M.exo_names), x(k) = s.shocks_std.(n); else, x(k) = s.measurement_errors_std.(n); end
    elseif startsWith(n, 'corr ')
        n = strsplit(n(6:end), ', ');
        if ismember(n{1}, M.exo_names), x(k) = s.shocks_corr.([n{1} '_' n{2}]); else, x(k) = s.measurement_errors_corr.([n{1} '_' n{2}]); end
    else
        x(k) = s.parameters.(n);
    end
end
end

function points = fixed_points(x0, x1, B, names)
% the starting values, the estimates, points around the starting values (within the bounds), points outside each bound, and points without a unique solution
points = {'start', x0; 'end', x1};
s = RandStream('mt19937ar', 'Seed', 7);
for k = 1:3
    x = x0 .* (1 + 0.1*(2*rand(s, numel(x0), 1) - 1));
    near = ~(x > B.lb & x < B.ub);
    x(near) = x0(near);
    points(end+1, :) = {sprintf('near%d', k), x}; %#ok<AGROW>
end
i = find(isfinite(B.lb), 1);
if ~isempty(i), x = x0; x(i) = B.lb(i) - 0.1; points(end+1, :) = {'below', x}; end
i = find(isfinite(B.ub), 1);
if ~isempty(i), x = x0; x(i) = B.ub(i) + 0.2; points(end+1, :) = {'above', x}; end
for n = {'phipi', 0.6; 'psi1', 0.4}'
    i = find(strcmp(names, n{1}));
    if ~isempty(i), x = x0; x(i) = n{2}; x(strcmp(names, 'psi2')) = 0.01; points(end+1, :) = {'indeterminate', x}; end %#ok<AGROW>
end
end

function put(fid, quantity, v, names)
v = full(v(:));
for k = 1:numel(v)
    n = '';
    if nargin > 3, n = strrep(names{k}, ', ', ' '); end
    fprintf(fid, '%s,%d,%s,%.17g\n', quantity, k, n, v(k));
end
end

function fid = open_csv(outdir, file, what, status)
fid = fopen(fullfile(outdir, file), 'w');
fx('header', fid, what, 'make_fixtures.m', status);
end
