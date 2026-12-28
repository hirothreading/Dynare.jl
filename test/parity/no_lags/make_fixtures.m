% MATLAB Dynare 7.2 reference fixtures for models without lags, without leads, or without either (README.md). Run through
% run_matlab.sh, in a temporary folder, on the stock Dynare 7.2 files. Runs every case of cases.txt with dynare(); no
% expected value is typed in.
%
% Output (OUT_DIR):
%   data_<model>.csv  the observations of the estimation and smoother cases: the first-order solution of the model with fixed shocks
%   fixtures.csv  ragged rows without header: case,object,name,v1,... (%.17g). Matrices row by row (name = row, or block:row)
%                 steady_state,<var>  oo_.steady_state
%                 eigval,abs          sort(abs(oo_.dr.eigval)) (nothing for a static model)
%                 order_var; ys; ghx, ghu, ghxx, ghxu, ghuu, ghs2, ghxxx, ghxxu, ghxuu, ghuuu, ghxss, ghuss  oo_.dr (DR order)
%                 simult,<var>        simult_ from the steady state with fixed shocks (simult_shocks)
%                 exo_simul,<shock>; stoch_simul,<var>   oo_.exo_simul, oo_.endo_simul (stoch_simul with periods)
%                 mean; var; autocorr,<lag>:<row>; contemporaneous_correlation; variance_decomposition;
%                 conditional_variance_decomposition,<shock>:<row>   oo_
%                 irf,<var>_<shock>   oo_.irfs
%                 endo_simul,<var>; error   perfect foresight
%                 forecast,<field>:<var>;  smoothed,<var>;  smoothed_shock,<shock>
%                 loglik; param,<name>  dsge_likelihood with riccati_tol = -1 (the full filter in every period), and the point
%                 osr_param,<name>; osr_objective;  welfare,<field>
%   info.csv      case,kind,value: failed (0/1); message (of the error); status (of the simulation)
stock = use_stock_dynare72();
outdir = getenv('OUT_DIR');
global M_ oo_ options_ estim_params_ bayestopt_
lines = strsplit(strtrim(fileread('cases.txt')), newline);
only = getenv('ONLY');
% data
observed = {'fwd', {'q', 'r'}; 'bwd', {'y', 'k'}; 'static', {'y', 'w'}; 'mixed', {'y', 'c'}};
for k = 1:size(observed, 1)
    model = observed{k, 1};
    write_case(['zz_' model], model, '', 'shocks; var e; stderr 0.02; var u; stderr 0.01; end; steady; stoch_simul(order=1, irf=0, nograph, noprint);');
    fx('clear');
    global M_ oo_ options_ estim_params_ bayestopt_ %#ok<REDEFGL>
    dynare(['zz_' model], 'noclearall', 'nolog', 'nograph');
    t = (1:30)';
    y = simult_(M_, options_, oo_.dr.ys, oo_.dr, [0.02*sin(1.7*t) 0.01*cos(2.3*t)], 1);
    f = fopen(sprintf('data_%s.csv', model), 'w');
    fprintf(f, '%s\n', strjoin(observed{k, 2}, ','));
    [~, i] = ismember(observed{k, 2}, M_.endo_names);
    fprintf(f, '%.10f,%.10f\n', y(i, 2:end));
    fclose(f);
    copyfile(sprintf('data_%s.csv', model), outdir);
end
fv = fopen(fullfile(outdir, 'fixtures.csv'), 'w');
fi = fopen(fullfile(outdir, 'info.csv'), 'w');
fx('header', fv, 'Models without lags or leads, ragged rows without header: case,object,name,values.', 'make_fixtures.m', stock);
fx('header', fi, 'Information on the runs: case,kind,value.', 'make_fixtures.m', stock);
for k = 1:numel(lines)
    if startsWith(lines{k}, '#'), continue, end
    c = strtrim(strsplit(lines{k}, '|'));
    name = c{1};
    if ~isempty(only) && ~ismember(name, strsplit(only, ',')), continue, end
    write_case(name, c{2}, c{3}, c{4});
    fx('clear');
    global M_ oo_ options_ estim_params_ bayestopt_ %#ok<REDEFGL>
    rng(1);
    message = '';
    failed = 0;
    fprintf('\n##### case %s\n', name);
    try
        dynare(name, 'noclearall', 'nolog', 'nograph');
    catch ME
        failed = 1;
        message = strtrim(regexprep(ME.message, '[\s,]+', ' '));
        fprintf('##### failed: %s\n', message);
    end
    fprintf(fi, '%s,failed,%d\n', name, failed);
    if failed
        fprintf(fi, '%s,message,%s\n', name, message);
        continue
    end
    for i = 1:M_.endo_nbr, rowe('steady_state', M_.endo_names{i}, oo_.steady_state(i), fv, name); end
    dr = oo_.dr;
    if isfield(dr, 'eigval'), rowe('eigval', 'abs', sort(abs(dr.eigval)), fv, name); end
    if isfield(dr, 'ghu')
        rowe('order_var', '', dr.order_var, fv, name);
        rowe('ys', '', dr.ys, fv, name);
        for g = {'ghx', 'ghu', 'ghxx', 'ghxu', 'ghuu', 'ghs2', 'ghxxx', 'ghxxu', 'ghxuu', 'ghuuu', 'ghxss', 'ghuss'}
            if isfield(dr, g{1}), matrix(g{1}, '', dr.(g{1}), fv, name); end
        end
        order = 1;
        if isfield(dr, 'ghxxx'), order = 3; elseif isfield(dr, 'ghxx'), order = 2; end
        if ~startsWith(c{2}, 'policy')
            t = (1:8)';
            o = options_; o.order = order; o.k_order_solver = options_.k_order_solver || order == 3;
            y = simult_(M_, o, dr.ys, dr, [0.02*sin(1.7*t) 0.01*cos(2.3*t)], order);
            for i = 1:M_.endo_nbr, rowe('simult', M_.endo_names{i}, y(i, :), fv, name); end
        end
    end
    if endsWith(name, '_sim')
        for i = 1:M_.exo_nbr, rowe('exo_simul', M_.exo_names{i}, oo_.exo_simul(:, i), fv, name); end
        for i = 1:M_.endo_nbr, rowe('stoch_simul', M_.endo_names{i}, oo_.endo_simul(i, :), fv, name); end
    end
    for g = {'mean', 'var', 'contemporaneous_correlation', 'variance_decomposition'}
        if isfield(oo_, g{1}), matrix(g{1}, '', oo_.(g{1}), fv, name); end
    end
    if isfield(oo_, 'autocorr')
        for i = 1:numel(oo_.autocorr), matrix('autocorr', sprintf('%d:', i), oo_.autocorr{i}, fv, name); end
    end
    if isfield(oo_, 'conditional_variance_decomposition')
        d = oo_.conditional_variance_decomposition;
        for i = 1:size(d, 3), matrix('conditional_variance_decomposition', sprintf('%d:', i), d(:, :, i), fv, name); end
    end
    if isfield(oo_, 'irfs') && isstruct(oo_.irfs), fields('irf', '', oo_.irfs, fv, name); end
    if isfield(oo_, 'deterministic_simulation') && isfield(oo_.deterministic_simulation, 'status')
        d = oo_.deterministic_simulation;
        fprintf(fi, '%s,status,%d\n', name, d.status);
        if isfield(d, 'error'), rowe('error', '', d.error, fv, name); end
        for i = 1:M_.endo_nbr, rowe('endo_simul', M_.endo_names{i}, oo_.endo_simul(i, :), fv, name); end
    end
    if isfield(oo_, 'forecast')
        for g = {'Mean', 'HPDinf', 'HPDsup'}, fields('forecast', [g{1} ':'], oo_.forecast.(g{1}), fv, name); end
    end
    if isfield(oo_, 'SmoothedVariables'), fields('smoothed', '', oo_.SmoothedVariables, fv, name); end
    if isfield(oo_, 'SmoothedShocks'), fields('smoothed_shock', '', oo_.SmoothedShocks, fv, name); end
    if isfield(oo_, 'osr')
        fields('osr_param', '', oo_.osr.optim_params, fv, name);
        rowe('osr_objective', '', oo_.osr.objective_function, fv, name);
    end
    if isfield(oo_, 'planner_objective_value') && isstruct(oo_.planner_objective_value)
        v = oo_.planner_objective_value;
        rowe('welfare', 'unconditional', v.unconditional, fv, name);
        if isstruct(v.conditional)
            fields('welfare', 'conditional.', v.conditional, fv, name);
        else
            rowe('welfare', 'conditional', v.conditional, fv, name);
        end
    end
    if endsWith(name, '_est')
        [dataset, dataset_info, x, ~, M0, options0, oo0, ep0, bt0, bounds] = ...
            dynare_estimation_init({}, M_.fname, [], M_, options_, oo_, estim_params_, bayestopt_);
        options0 = select_qz_criterium_value(options0);
        options0.riccati_tol = -1;
        options0.analytic_derivation = 0;
        M0 = set_all_parameters(x, ep0, M0);
        [fval, info] = dsge_likelihood(x, dataset, dataset_info, options0, M0, ep0, bt0, bounds, oo0.dr, ...
                                       oo0.steady_state, oo0.exo_steady_state, oo0.exo_det_steady_state, []);
        assert(info(1) == 0);
        for i = 1:numel(x), rowe('param', bt0.name{i}, x(i), fv, name); end
        rowe('loglik', '', -(fval + priordens(x, bt0.pshape, bt0.p6, bt0.p7, bt0.p3, bt0.p4)), fv, name);
    end
end
fclose(fv); fclose(fi);
fprintf('make_fixtures: done\n');

function write_case(name, model, defines, commands)
% the .mod file of a case, as test_no_lags.jl writes it
    f = fopen([name '.mod'], 'w');
    for d = strsplit(strtrim(defines))
        if ~isempty(d{1}), fprintf(f, '@#define %s\n', strrep(d{1}, '=', ' = ')); end
    end
    fprintf(f, '%s\n%s\n', fileread([model '.mod']), commands);
    fclose(f);
end

function fields(object, prefix, s, fv, name)
    for g = fieldnames(s)'
        if isnumeric(s.(g{1})), rowe(object, [prefix g{1}], s.(g{1}), fv, name); end
    end
end

function matrix(object, prefix, x, fv, name)
    for i = 1:size(x, 1), rowe(object, sprintf('%s%d', prefix, i), x(i, :), fv, name); end
end

function rowe(object, var, value, fv, name)
    if ~isreal(value), error('%s %s %s: complex value', name, object, var); end
    fx('row', fv, sprintf('%s,%s,%s', name, object, var), value);
end
