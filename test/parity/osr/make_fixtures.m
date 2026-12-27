% MATLAB Dynare 7.2 reference fixtures for osr (README.md). Run through run_matlab.sh, in a temporary folder, on the stock
% Dynare 7.2 files. Runs every case of cases.txt with dynare(); no expected value is typed in.
%
% To record what the optimizer does, two files of Dynare are copied into the temporary folder with added lines, which only
% store values in global variables: optimization/penalty_objective_function.m (every evaluation of the objective by csminwel) and
% optimization/dynare_minimize_objective.m (the start, the options and the results of each call of csminwel).
%
% Output (OUT_DIR):
%   fixtures.csv  ragged rows without header: case,object,name,v1,... (%.17g)
%                 the state left by the commands: param, dr_ys, ghx (<var>:<state>), ghu (<var>:<shock>), mean, var (columns:
%                 oo_.var_list; variance: the diagonal only), autocorr<k>, condvardec, irf, welfare, osr (objective_function, error_indicator, iterations,
%                 funcCount, exitflag), optim_param
%                 run<k>,<field>           the k-th call of csminwel: x0, x (the optimum), fval, crit, nit, epsilon, H0_diagonal, iterations,
%                                          funcCount, exitflag, trace_length, rand_used (whether random numbers were drawn)
%   traces.csv    case,run,evaluation,info1,info4,fval,x1,...: the calls of the objective by csminwel, with the penalty added
%   points.csv    case,point,quantity,values: x (the parameters), loss, info1, info4, vx: osr.objective called directly
%   info.csv      case,kind,value: failed (0/1), message (of the error), optim_message, osr_params, var_list, order (options_.order)
stock = use_stock_dynare72();
outdir = getenv('OUT_DIR');
global M_ oo_ options_ OSR_TRACE OSR_RUNS
instrument('penalty_objective_function', sprintf('if info(1)\n    fval = base_penalty + info(4);\nend'), ...
    ['global OSR_TRACE OSR_RUNS; info4_ = 0; if numel(info) >= 4, info4_ = info(4); end; ' ...
     'OSR_TRACE{numel(OSR_RUNS)}(end+1, :) = [info(1) info4_ fval x(:)''];'], '');
instrument('dynare_minimize_objective', ...
    'csminwel1(objective_function, start_par_value, H0, analytic_grad, crit, nit, numgrad, epsilon, Verbose, Save_files, varargin{:});', ...
    ['global OSR_RUNS OSR_TRACE; OSR_RUNS{end}.x = opt_par_values; OSR_RUNS{end}.fval = fval; OSR_RUNS{end}.iterations = iterations; ' ...
     'OSR_RUNS{end}.funcCount = funcCount; OSR_RUNS{end}.exitflag = exitflag; OSR_RUNS{end}.message = message; ' ...
     'OSR_RUNS{end}.rand_used = ~isequal(OSR_RUNS{end}.rng.State, getfield(rng, ''State''));'], ...
    ['global OSR_RUNS OSR_TRACE; OSR_RUNS{end+1} = struct(''x0'', start_par_value, ''crit'', crit, ''nit'', nit, ''epsilon'', epsilon, ''H0'', H0, ''rng'', rng); ' ...
     'OSR_TRACE{numel(OSR_RUNS)} = [];']);
clear functions
rehash
assert(startsWith(which('penalty_objective_function'), pwd) && startsWith(which('dynare_minimize_objective'), pwd), 'the copies are not used');

lines = strsplit(strtrim(fileread('cases.txt')), newline);
only = getenv('ONLY');
fv = fopen(fullfile(outdir, 'fixtures.csv'), 'w');
fi = fopen(fullfile(outdir, 'info.csv'), 'w');
ft = fopen(fullfile(outdir, 'traces.csv'), 'w');
fp = fopen(fullfile(outdir, 'points.csv'), 'w');
fx('header', fv, 'Results of osr, ragged rows without header: case,object,name,values.', 'make_fixtures.m', stock);
fx('header', fi, 'Information on the osr runs: case,kind,value.', 'make_fixtures.m', stock);
fx('header', ft, 'Evaluations of the objective by csminwel: case,run,evaluation,info1,info4,value with the penalty,parameters.', 'make_fixtures.m', stock);
fx('header', fp, 'osr.objective at fixed points: case,point,quantity,values.', 'make_fixtures.m', stock);
for k = 1:numel(lines)
    if startsWith(lines{k}, '#'), continue, end
    f = strsplit(strtrim(lines{k}), '|', 'CollapseDelimiters', false);
    [name, model, defines, flags, commands] = deal(f{:});
    if ~isempty(only) && ~ismember(name, strsplit(only, ',')), continue, end
    fid = fopen([name '.mod'], 'w');
    fwrite(fid, [fileread([model '.mod']) newline commands newline]);
    fclose(fid);
    args = strsplit(strtrim(defines));
    args = args(~cellfun(@isempty, args));
    fx('clear');
    clear lyapunov_symm dyn_first_order_solver   % their persistent variables
    global M_ oo_ options_ %#ok<REDEFGL>
    OSR_TRACE = {};
    OSR_RUNS = {};
    message = '';
    failed = 0;
    fprintf('\n##### case %s\n', name);
    t0 = tic;
    try
        dynare(name, args{:}, 'noclearall', 'nolog', 'nograph');
    catch ME
        failed = 1;
        message = strtrim(regexprep(ME.message, '[\s,]+', ' '));
        fprintf('##### failed: %s\n', message);
    end
    fprintf('##### %s: %.1f s\n', name, toc(t0));
    fprintf(fi, '%s,failed,%d\n', name, failed);
    if failed, fprintf(fi, '%s,message,%s\n', name, message); end
    % the calls of csminwel
    for r = 1:numel(OSR_RUNS)
        R = OSR_RUNS{r};
        if ~isfield(R, 'x'), continue, end
        for q = {'x0', 'x', 'fval', 'crit', 'nit', 'epsilon', 'iterations', 'funcCount', 'exitflag', 'rand_used'}
            rowe(sprintf('run%d', r), q{1}, double(R.(q{1})), fv, name);
        end
        rowe(sprintf('run%d', r), 'H0_diagonal', diag(R.H0), fv, name);
        rowe(sprintf('run%d', r), 'trace_length', size(OSR_TRACE{r}, 1), fv, name);
        fprintf(fi, '%s,run%d_message,%s\n', name, r, R.message);
        if any(flags == 't')
            for e = 1:size(OSR_TRACE{r}, 1), fx('row', ft, sprintf('%s,%d,%d', name, r, e), OSR_TRACE{r}(e, :)); end
        end
    end
    if failed, continue, end
    fprintf(fi, '%s,order,%d\n', name, options_.order);
    fprintf(fi, '%s,osr_params,%s\n', name, strjoin(M_.osr.param_names(:)', ' '));
    fprintf(fi, '%s,var_list,%s\n', name, strjoin(oo_.var_list(:)', ' '));
    fprintf(fi, '%s,optim_message,%s\n', name, oo_.osr.optimization_info.message);
    rowe('osr', 'objective_function', oo_.osr.objective_function, fv, name);
    rowe('osr', 'error_indicator', oo_.osr.error_indicator, fv, name);
    for q = {'iterations', 'funcCount', 'exitflag'}, rowe('osr', q{1}, oo_.osr.optimization_info.(q{1}), fv, name); end
    for q = fieldnames(oo_.osr.optim_params)', rowe('optim_param', q{1}, oo_.osr.optim_params.(q{1}), fv, name); end
    for i = 1:M_.param_nbr, rowe('param', M_.param_names{i}, M_.params(i), fv, name); end
    dr = oo_.dr;
    states = M_.endo_names(dr.order_var(M_.nstatic+(1:M_.nspred)));
    for i = 1:M_.endo_nbr
        rowe('dr_ys', M_.endo_names{i}, dr.ys(i), fv, name);
        if startsWith(name, 'union') && ~ismember(M_.endo_names{i}, {'pi_A_Hat', 'c_A_Gap', 'g_B_Gap', 'tt_B_Gap', 'p_A_Hat', 'Kdebt_B'}), continue, end
        for j = 1:M_.nspred, rowe('ghx', [M_.endo_names{i} ':' states{j}], dr.ghx(dr.inv_order_var(i), j), fv, name); end
        for j = 1:M_.exo_nbr, rowe('ghu', [M_.endo_names{i} ':' M_.exo_names{j}], dr.ghu(dr.inv_order_var(i), j), fv, name); end
    end
    vars = oo_.var_list;
    for i = 1:numel(vars)
        if startsWith(name, 'union') && ~ismember(vars{i}, {'pi_A_Hat', 'c_A_Gap', 'g_B_Gap', 'tt_B_Gap', 'p_A_Hat', 'Kdebt_B'}), continue, end
        rowe('mean', vars{i}, oo_.mean(i), fv, name);
        if startsWith(name, 'union'), rowe('variance', vars{i}, oo_.var(i, i), fv, name); else, rowe('var', vars{i}, oo_.var(i, :), fv, name); end
        if startsWith(name, 'union'), continue, end
        for s = 1:options_.ar, rowe(sprintf('autocorr%d', s), vars{i}, oo_.autocorr{s}(i, :), fv, name); end
        if isfield(oo_, 'conditional_variance_decomposition')
            c = oo_.conditional_variance_decomposition;
            for s = 1:size(c, 2), rowe('condvardec', sprintf('%s:%d', vars{i}, s), squeeze(c(i, s, :)), fv, name); end
        end
    end
    if isfield(oo_, 'irfs') && isstruct(oo_.irfs)
        for g = fieldnames(oo_.irfs)', rowe('irf', g{1}, oo_.irfs.(g{1}), fv, name); end
    end
    if isfield(oo_, 'planner_objective_value')
        v = oo_.planner_objective_value;
        rowe('welfare', 'unconditional', v.unconditional, fv, name);
        rowe('welfare', 'conditional', v.conditional, fv, name);
    end
    if any(flags == 'p')
        % osr.objective at fixed points around the start of the last command, with the options of that command
        points = fixed_points(OSR_RUNS{end}.x0);
        i_params = zeros(numel(M_.osr.param_names), 1);
        for i = 1:numel(i_params), i_params(i) = find(strcmp(M_.osr.param_names{i}, M_.param_names)); end
        o = options_;
        o.noprint = true;
        if isempty(o.qz_criterium), o.qz_criterium = 1+1e-6; end
        oo = oo_;
        oo.dr = set_state_space(oo.dr, M_);
        i_var = unique(M_.osr.variable_indices);
        W = M_.osr.variable_weights;
        for e = 1:size(points, 2)
            if any(flags == '7')
                [~, loss, info] = evalc('osr.objective(points(:, e), M_, oo, o, i_params)');
                vx = [];
            else
                [~, loss, info, ~, ~, vx] = evalc('osr.objective(points(:, e), M_, oo, o, i_params, oo.dr.inv_order_var(i_var), W(i_var, i_var))');
            end
            info4 = 0;
            if numel(info) >= 4, info4 = info(4); end
            fx('row', fp, sprintf('%s,%d,x', name, e), points(:, e));
            fx('row', fp, sprintf('%s,%d,loss', name, e), loss);
            fx('row', fp, sprintf('%s,%d,info1', name, e), info(1));
            fx('row', fp, sprintf('%s,%d,info4', name, e), info4);
            if ~isempty(vx) && numel(vx) <= 25, fx('row', fp, sprintf('%s,%d,vx', name, e), vx); end
        end
    end
end
fclose(fv); fclose(fi); fclose(ft); fclose(fp);
fprintf('make_fixtures: done\n');

function X = fixed_points(x0)
% the start, all its elements multiplied by a number, or one of them
    X = x0*[1 0.5 0.9 1.1 1.5 2 5 10 100 0 -1 -3 -10];
    if numel(x0) > 1
        for i = 1:numel(x0)
            for m = [0.7 3 -1]
                x = x0; x(i) = m*x(i);
                X(:, end+1) = x; %#ok<AGROW>
            end
        end
    end
end

function instrument(name, anchor, after, before)
% writes a copy of a file of Dynare into the current folder with lines added after (and before) the line that ends with anchor
    src = fileread(which(name));
    assert(numel(strfind(src, anchor)) == 1, 'instrument: anchor not found in %s', name);
    if ~isempty(before)
        call = '[fval,opt_par_values,~,inverse_hessian_mat,iterations,funcCount,exitflag,message] = ...';
        assert(numel(strfind(src, call)) == 1, 'instrument: call not found in %s', name);
        src = strrep(src, call, [before newline call]);
    end
    fid = fopen([name '.m'], 'w');
    fwrite(fid, strrep(src, anchor, [anchor newline after]));
    fclose(fid);
end

function rowe(object, var, value, fv, name)
    if ~isreal(value)
        fx('row', fv, sprintf('%s,%s_imaginary,%s', name, object, var), imag(value));
        value = real(value);
    end
    fx('row', fv, sprintf('%s,%s,%s', name, object, var), value);
end
