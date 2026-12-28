% Fixtures of the parity test of GMM and SMM (README.md). Run it through run_matlab.sh. Uses MATLAB Dynare 7.2 routines only; no expected value is typed in here.
%
% Dynare's files run as they are, with these exceptions, copies in the (temporary) current folder:
% - optimization/penalty_objective_function.m also records each evaluation of the objective by newrat and csminwel;
% - in the cases with order = 3, +mom/default_option_mom_values.m also sets options_mom_.verbosity: without it Dynare 7.2 stops at order 3 (README.md);
% - in the case rbc_me, +mom/run.m trims both tails of the measurement errors with bounded_shock_support (it trims the lower one twice).
%
% Files, for each case (the name of its .mod file; ONLY=case1,case2 for some):
% - fixtures_<case>.csv: starting values, bounds, moments of the data, weighting matrices, estimates, standard errors, J test, moments of the model;
% - points_<case>.csv: the objective at fixed points (value, error code, penalty, distance, moments), for several orders and data options;
% - trace_<case>.csv: the evaluations of newrat and csminwel, in order, with the sum of the elements of Sw, which tells the stages apart;
% - shocks_<case>.csv: the standard normal numbers of SMM before bounded_shock_support; table_<case>.txt: the comparison table.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
outdir = getenv('OUT_DIR');
only = strsplit(getenv('ONLY'), ',');
dynare_config();
record_optimizer(fileparts(which('dynare')));
cases = {'ansch_gmm', 'ansch_prior', 'ansch_orders', 'ansch_smm', 'ansch_smm_search', 'rbc_gmm', 'rbc_me', 'sw_gmm', 'nkm_gmm'};
order3 = {'ansch_orders', 'ansch_smm', 'rbc_gmm'};
global TRACE
for c = cases
    if ~isempty(only{1}) && ~ismember(c{1}, only), continue; end
    status = stock_status;
    anchor = 'options_mom_.occbin.smoother.status = false;';
    reps = {};
    if ismember(c{1}, order3)
        reps = {anchor, [anchor newline 'options_mom_.verbosity = options_.verbosity;']};
        status = [status '; +mom/default_option_mom_values.m with options_mom_.verbosity']; %#ok<AGROW>
    end
    use_replaced_dynare72('+mom/default_option_mom_values.m', reps);
    if ~nudged()   % (make_noise.m has its own copy of +mom/run.m)
        reps = {};
        if strcmp(c{1}, 'rbc_me')
            line = 'temp_shocks_ME(temp_shocks_ME<-2) = -2;';
            reps = {[line newline '        ' line], [line newline '        temp_shocks_ME(temp_shocks_ME>2) = 2;']};
            status = [status '; +mom/run.m with both tails of the measurement errors trimmed']; %#ok<AGROW>
        end
        use_replaced_dynare72('+mom/run.m', reps);
    end
    assert(startsWith(which('penalty_objective_function'), pwd), 'the copy of penalty_objective_function is not used');
    fx('clear');
    TRACE = [];
    dynare(c{1}, 'noclearall', 'nograph');
    write_case(c{1}, outdir, status, evalin('base', 'estim_params_'), evalin('base', 'M_'));   % (dynare runs in the base workspace)
    fprintf('make_fixtures: case %s written\n', c{1});
end
fprintf('make_fixtures: done\n');

%% local functions
function t = nudged()
global MOM_NUDGE
t = ~isempty(MOM_NUDGE);
end

function write_case(name, outdir, status, raw_estim_params, raw_M)
global TRACE
S = load(fullfile(name, 'method_of_moments', [name '_mom_results.mat']));
[oo, o, M, ep, b] = deal(S.oo_, S.options_mom_, S.M_, S.estim_params_, S.bayestopt_);
names = b.name;
smm = strcmp(o.mom.mom_method, 'SMM');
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
field = lower(o.mom.mom_method);
mode = estimates(oo.mom.([field '_mode']), names, M);
W = oo.mom.weighting_info;
fid = open_csv(outdir, ['fixtures_' name '.csv'], [o.mom.mom_method ', case ' name], status);
fprintf(fid, 'quantity,index,name,value\n');
put(fid, 'x0', x0, names);
put(fid, 'lb', B.lb, names);
put(fid, 'ub', B.ub, names);
put(fid, 'nobs', o.nobs);
put(fid, 'data_moments', oo.mom.data_moments);
put(fid, 'm_data_first', oo.mom.m_data(1, :));
put(fid, 'm_data_last', oo.mom.m_data(end, :));
put(fid, 'W_optimal', mom.optimal_weighting_matrix(oo.mom.m_data, oo.mom.data_moments, o.mom.bartlett_kernel_lag));
put(fid, 'W_optimal_model', mom.optimal_weighting_matrix(oo.mom.m_data, oo.mom.model_moments, o.mom.bartlett_kernel_lag));
put(fid, 'Sw', W.Sw);
put(fid, 'Woptflag', W.Woptflag);
put(fid, 'mode', mode, names);
put(fid, 'std', estimates(oo.mom.([field '_std_at_mode']), names, M), names);
o.mom.vector_output = false;
f = @(x, d, Sw, options) evaluate(x, d, Sw, options, M, ep, b, B, oo);
r = f(mode, oo.mom.data_moments, W, o);
put(fid, 'fval', r.fval);
[~, ~, V] = evalc(['mom.standard_errors(mode, @mom.objective_function, oo.mom.model_moments, [], oo.mom.m_data, oo.mom.data_moments, W, o, M, ep, b, B, ' ...
                   'oo.dr, oo.steady_state, oo.exo_steady_state, oo.exo_det_steady_state)']);
put(fid, 'covariance', V);
put(fid, 'Q', oo.mom.Q);
put(fid, 'model_moments', oo.mom.model_moments);
put(fid, 'J_test', [oo.mom.J_test.j_stat oo.mom.J_test.degrees_freedom oo.mom.J_test.p_val]);
fclose(fid);
check_file = fullfile(name, 'graphs', [name '_check_plot_data.mat']);
if o.mode_check.status
    s = load(check_file);
    fid = open_csv(outdir, ['mode_check_' name '.csv'], ['mcheck.cross of mode_check.m, case ' name], status);
    fprintf(fid, 'parameter,x,objective,second\n');
    fields = fieldnames(s.mcheck.cross);
    for k = 1:numel(fields), fprintf(fid, '%d,%.17g,%.17g,%.17g\n', [k*ones(size(s.mcheck.cross.(fields{k}), 1), 1) s.mcheck.cross.(fields{k})]'); end
    fclose(fid);
end
fid = open_csv(outdir, ['table_' name '.txt'], ['the table of display_comparison_moments_irfs.m, case ' name], status);
fprintf(fid, '%s', evalc('mom.display_comparison_moments_irfs(M, o, oo.mom.data_moments, oo.mom.model_moments);'));
fclose(fid);
if ~isempty(TRACE)
    fid = open_csv(outdir, ['trace_' name '.csv'], ['the evaluations of the objective by newrat and csminwel, in order, case ' name], status);
    fprintf(fid, '%s,fval,info1,info4,sum_Sw\n', strjoin(strrep(names', ', ', ' '), ','));
    fprintf(fid, [strjoin(repmat({'%.17g'}, 1, numel(names) + 4), ',') '\n'], TRACE');
    fclose(fid);
end
if smm, write_shocks(name, outdir, status, o, M); end
write_points(name, outdir, status, x0, mode, names, B, o, M, oo, W, f);
end

function write_shocks(name, outdir, status, o, M)
s = RandStream('mt19937ar', 'Seed', o.mom.seed);          % as +mom/run.m
z = randn(s, o.mom.long + o.mom.burnin, M.exo_nbr);
m = randn(s, o.mom.long, length(M.H));
if o.mom.bounded_shock_support
    assert(isequal(max(min(z, 2), -2), o.mom.shock_series));
    assert(isequal(M.H, 0) || isequal(max(min(m, 2), -2), o.mom.ME_shock_series));
else
    assert(isequal(z, o.mom.shock_series) && isequal(m, o.mom.ME_shock_series));
end
for part = {'structural', 'measurement'}
    x = z;
    if strcmp(part{1}, 'measurement'), x = m; end
    if strcmp(part{1}, 'measurement') && isequal(M.H, 0), continue, end      % no measurement errors
    fid = open_csv(outdir, ['shocks_' name '_' part{1} '.csv'], ['the standard normal numbers of SMM (' part{1} '), case ' name], status);
    fprintf(fid, '%s\n', strjoin(arrayfun(@(k) sprintf('z%d', k), 1:size(x, 2), 'UniformOutput', false), ','));
    fprintf(fid, [strjoin(repmat({'%.17g'}, 1, size(x, 2)), ',') '\n'], x');
    fclose(fid);
end
end

function write_points(name, outdir, status, x0, mode, names, B, o, M, oo, W, f)
% variants: a label and the changes of the options
switch name
    case 'ansch_orders'
        v = {'order1', {'order', 1}; 'order2', {'order', 2}; 'order3', {'order', 3}; 'order1_prefilter', {'order', 1, 'prefilter', 1}; ...
             'order2_prefilter', {'order', 2, 'prefilter', 1}; 'order3_prefilter', {'order', 3, 'prefilter', 1}; ...
             'order2_k_order_solver', {'order', 2, 'k_order_solver', true}};
    case {'rbc_gmm'}
        % (uncentered moments of these persistent series are so collinear that their optimal weighting matrix is rounding noise: the identity)
        v = {'order1_prefilter', {'order', 1}; 'order2_prefilter', {'order', 2}; 'order3_prefilter', {'order', 3}; ...
             'order1_identity', {'order', 1, 'prefilter', 0}; 'order2_identity', {'order', 2, 'prefilter', 0}; 'order3_identity', {'order', 3, 'prefilter', 0}};
    case 'ansch_smm'
        v = {'order1', {'order', 1}; 'order2_pruning', {'order', 2}; 'order2_no_pruning', {'order', 2, 'pruning', false}; 'order3_pruning', {'order', 3}; ...
             'order3_no_pruning', {'order', 3, 'pruning', false}; 'prefilter', {'order', 2, 'prefilter', 1}; 'hp_filter', {'order', 2, 'hp_filter', 1600}; ...
             'one_sided_hp_filter', {'order', 2, 'one_sided_hp_filter', 1600}; 'bandpass', {'order', 2, 'bandpass', [8 20]}};
    case 'rbc_me'
        v = {'order1_identity', {'order', 1, 'prefilter', 0}; 'order2_identity', {'order', 2, 'prefilter', 0}; 'prefilter', {'order', 2}};
    case 'nkm_gmm'
        v = {'order1', {'order', 1}; 'order2', {'order', 2}; 'order1_identity', {'order', 1, 'prefilter', 0}; 'order2_identity', {'order', 2, 'prefilter', 0}};
    otherwise
        v = {'plain', {}};
end
fid = open_csv(outdir, ['points_' name '.csv'], ['the objective of ' o.mom.mom_method ' at fixed points, case ' name], status);
fprintf(fid, 'point,variant,quantity,index,value\n');
points = fixed_points(x0, mode, B, names);
for k = 1:size(v, 1)
    p = o;
    if ~isempty(v{k, 2}), p.k_order_solver = false; p.verbosity = 1; end
    for j = 1:2:numel(v{k, 2})
        if strcmp(v{k, 2}{j}, 'bandpass')
            p.bandpass.indicator = true; p.bandpass.passband = v{k, 2}{j+1}; p.bandpass.K = 12;
        else
            p.(v{k, 2}{j}) = v{k, 2}{j+1};
        end
    end
    if p.order > 2, p.k_order_solver = true; end
    [data_moments, m_data] = data_side(p, M, oo);
    % the weighting matrix: the diagonal of the optimal one at the moments of the data, or the identity
    Sw = struct('Sw', chol(diag(diag(mom.optimal_weighting_matrix(m_data, data_moments, p.mom.bartlett_kernel_lag)))), 'Woptflag', false);
    if endsWith(v{k, 1}, '_identity'), Sw.Sw = eye(numel(data_moments)); end
    for q = {'data_moments', 'Sw'}
        if strcmp(q{1}, 'Sw'), d = diag(Sw.Sw); else, d = data_moments; end
        for i = 1:numel(d), fprintf(fid, 'data,%s,%s,%d,%.17g\n', v{k, 1}, q{1}, i, d(i)); end
    end
    for j = 1:size(points, 1)
        put_point(fid, points{j, 1}, v{k, 1}, points{j, 2}, f(points{j, 2}, data_moments, Sw, p));
    end
end
fclose(fid);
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

function r = evaluate(x, data_moments, W, o, M, ep, b, B, oo)
[fval, info, ~, ~, ~, Q, moments] = mom.objective_function(x, data_moments, W, o, M, ep, b, B, oo.dr, oo.steady_state, oo.exo_steady_state, oo.exo_det_steady_state);
r = struct('fval', fval, 'info1', info(1), 'info4', 0, 'Q', Q, 'moments', moments);
if info(1) ~= 0, r.info4 = info(4); end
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

function put_point(fid, point, variant, x, r)
r.x = x;
for q = {'x', 'fval', 'info1', 'info4', 'Q', 'moments'}
    v = r.(q{1});
    for k = 1:numel(v)
        fprintf(fid, '%s,%s,%s,%d,%.17g\n', point, variant, q{1}, k, v(k));
    end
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

function record_optimizer(root)
% objective_function(x, data_moments, weighting_info, ...): varargin{2} is weighting_info
original = fullfile(root, 'optimization', 'penalty_objective_function.m');
src = fileread(original);
anchor = sprintf('if info(1)\n    fval = base_penalty + info(4);\nend');
assert(numel(strfind(src, anchor)) == 1, 'anchor not found once in %s', original);
fid = fopen('penalty_objective_function.m', 'w');
fwrite(fid, strrep(src, anchor, sprintf(['%s\nglobal TRACE; info4_ = 0; if numel(info) >= 4, info4_ = info(4); end\n' ...
                                         'TRACE(end+1, :) = [x(:)'' fval info(1) info4_ sum(varargin{2}.Sw(:))];\n'], anchor)));
fclose(fid);
clear functions
rehash
end
