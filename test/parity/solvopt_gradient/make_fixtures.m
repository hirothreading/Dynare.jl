% MATLAB Dynare 7.2 reference fixtures for SolvOpt with an analytic gradient (README.md). Run through run_matlab.sh, in a temporary folder, on the stock Dynare
% 7.2 files; no expected value is typed in. SECTIONS (environment): replays, osr, estimation, mom (default: all); ONLY: names of cases.
%
% To record the searches of the commands, optimization/dynare_minimize_objective.m is copied into the temporary folder with changed lines around the call of
% solvopt with a gradient: analytic_gradient_wrapper.m is called through gradient_recorder.m, which stores every evaluation, and the start, options and
% results of the call are kept. The routine and the wrapper are Dynare's.
%
% Output (OUT_DIR), ragged rows without header, values in %.17g; <s> is replay, osr, est or mom:
%   <s>_fixtures.csv   case,object,name,values: the state left by the command; run<k>,<field>: the k-th search (replays: the only one)
%   <s>_traces.csv     case,run,evaluation,kind,info1,info4,value,x[,gradient]: the evaluations in order; kind 1: solvopt.m asks for the value, 2: for the gradient
%   <s>_info.csv       section,case,kind,value: failed, message, exit messages, warnings, what is printed about the gradient
%   replay_output.txt  what the routine prints in the cases with the flag o (after a line '=== case')
stock = use_stock_dynare72();
outdir = getenv('OUT_DIR');
sections = strsplit(getenv('SECTIONS'), ',');
if isempty(sections{1}), sections = {'replays', 'osr', 'estimation', 'mom'}; end
global M_ oo_ options_ SOLVOPT_TRACE SOLVOPT_RUNS SEARCH_NUDGE
if isempty(SEARCH_NUDGE), SEARCH_NUDGE = 0; end   % 1 to 4 in the runs of make_noise.m
dynare_config();
instrument();
default = solvopt_defaults();

if ismember('replays', sections)
    [fv, ft, fi] = start_files(outdir, 'replay', 'solvopt.m on the cases of replays.txt', stock);
    fo = fopen(fullfile(outdir, 'replay_output.txt'), 'w');
    fx('header', fo, 'What solvopt.m prints on the cases of replays.txt.', 'make_fixtures.m', stock);
    for c = read_cases('replays.txt')
        [name, objective, change, start, flags, opts] = deal(c{1}{:});
        o = default;
        for e = strsplit(opts, ';')
            if isempty(e{1}), continue, end
            kv = strsplit(e{1}, '=');
            assert(isfield(o, kv{1}));
            o.(kv{1}) = str2double(kv{2});
        end
        x0 = nudged(str2double(strsplit(start))');
        SOLVOPT_TRACE = {{}};
        f = @(x) gradient_recorder(@(x) analytic_objective(x, objective, change), x);
        [printed, x, fval, exitflag, n_f, n_g, ~, ~, iterations, message] = evalc('solvopt(x0, f, 1, [], [], o)');
        fprintf('%-20s %4d iterations, %5d values, %4d gradients, f = %.17g, exit flag %d, %s\n', name, iterations, n_f, n_g, fval, exitflag, message);
        % the evaluations as dynare_minimize_objective.m counts them
        q = {'x0', x0; 'x', x; 'fval', fval; 'exitflag', exitflag; 'iterations', iterations; 'funcCount', n_f + n_g - 1};
        for k = 1:size(q, 1), rowe('run1', q{k, 1}, double(q{k, 2}), fv, name); end
        fprintf(fi, 'replays,%s,message,%s\n', name, message);
        write_trace(ft, [name ',1'], SOLVOPT_TRACE{1});
        if any(flags == 'o'), fprintf(fo, '=== %s\n%s', name, printed); end
    end
    fclose(fv); fclose(ft); fclose(fo); fclose(fi);
end

if ismember('osr', sections)
    [fv, ft, fi] = start_files(outdir, 'osr', 'osr with opt_algo = 101 and analytic_derivation', stock);
    for c = read_cases('osr_cases.txt')
        [name, model, defines, ~, commands] = deal(c{1}{:});
        write_mod(name, [fileread([model '.mod']) newline commands newline]);
        args = strsplit(strtrim(defines));
        args = args(~cellfun(@isempty, args));
        fx('clear');
        clear lyapunov_symm dyn_first_order_solver   % their persistent variables
        global M_ oo_ options_ %#ok<REDEFGL>
        failed = run_case(name, args, fi, 'osr');
        write_runs(name, fv, ft, fi, 'osr', false);
        if failed, continue, end
        fprintf(fi, 'osr,%s,optim_message,%s\n', name, oo_.osr.optimization_info.message);
        rowe('osr', 'objective_function', oo_.osr.objective_function, fv, name);
        for q = {'iterations', 'funcCount', 'exitflag'}, rowe('osr', q{1}, oo_.osr.optimization_info.(q{1}), fv, name); end
        for q = fieldnames(oo_.osr.optim_params)', rowe('optim_param', q{1}, oo_.osr.optim_params.(q{1}), fv, name); end
        for i = 1:M_.param_nbr, rowe('param', M_.param_names{i}, M_.params(i), fv, name); end
        for i = 1:numel(oo_.var_list), rowe('variance', oo_.var_list{i}, oo_.var(i, i), fv, name); end
        % the steady state of the target variables (names in the order of the rows), which this option adds to the objective
        for i = unique(M_.osr.variable_indices)', rowe('steady_state', M_.endo_names{i}, oo_.dr.ys(i), fv, name); end
    end
    fclose(fv); fclose(ft); fclose(fi);
end

if ismember('estimation', sections)
    [fv, ft, fi] = start_files(outdir, 'est', 'estimation with mode_compute = 101 and analytic_derivation', stock);
    for c = read_cases('est_cases.txt')
        [name, model, flags, opts] = deal(c{1}{:});
        zeros_ = '';
        if any(flags == 'z'), zeros_ = ['ccs = 0; cinvs = 0; crdpi = 0;' newline]; end
        write_mod(name, [fileread([model '.mod']) newline zeros_ 'estimation(order=1, analytic_derivation, ' opts ', mh_replic=0, plot_priors=0, nograph);' newline]);
        fx('clear');
        clear lyapunov_symm dyn_first_order_solver
        global M_ oo_ options_ estim_params_ bayestopt_ %#ok<REDEFGL>
        failed = run_case(name, {}, fi, 'estimation');
        write_runs(name, fv, ft, fi, 'estimation', false);
        if failed, continue, end
        o = oo_.posterior.optimization;
        m = load(fullfile(name, 'Output', [name '_mode.mat']));
        fprintf(fi, 'estimation,%s,optim_message,%s\n', name, o.optimization_info.message);
        fprintf(fi, 'estimation,%s,parameters,%s\n', name, strjoin(m.parameter_names(:)', ' '));
        fprintf(fi, 'estimation,%s,derivation_mode,%d\n', name, options_.analytic_derivation_mode);
        for q = {'iterations', 'funcCount', 'exitflag'}, rowe('info', q{1}, o.optimization_info.(q{1}), fv, name); end
        rowe('mode', 'x', o.mode, fv, name);
        rowe('mode', 'fval', m.fval, fv, name);
        rowe('mode', 'hh', m.hh, fv, name);
        rowe('mode', 'Variance', o.Variance, fv, name);
        rowe('mode', 'laplace', oo_.MarginalDensity.LaplaceApproximation, fv, name);
    end
    fclose(fv); fclose(ft); fclose(fi);
end

if ismember('mom', sections)
    [fv, ft, fi] = start_files(outdir, 'mom', 'method_of_moments (GMM) with mode_compute = 101 and analytic_jacobian', stock);
    for c = read_cases('mom_cases.txt')
        [name, model, ~, opts] = deal(c{1}{:});
        text = fileread([model '.mod']);
        assert(numel(regexp(text, 'mode_compute = \d+')) == 1);
        write_mod(name, regexprep(text, 'mode_compute = \d+', opts));
        fx('clear');
        clear lyapunov_symm dyn_first_order_solver
        global M_ oo_ options_ estim_params_ bayestopt_ %#ok<REDEFGL>
        [failed, printed] = run_case(name, {}, fi, 'mom');
        write_runs(name, fv, ft, fi, 'mom', true);
        fprintf(fi, 'mom,%s,analytical_jacobian,%d\n', name, contains(printed, 'using analytical Jacobian'));
        if failed, continue, end
        S = load(fullfile(name, 'method_of_moments', [name '_mom_results.mat']));
        m = S.oo_.mom;
        names = S.bayestopt_.name;
        fprintf(fi, 'mom,%s,parameters,%s\n', name, strjoin(strrep(names(:)', ', ', ' '), ';'));
        rowe('mom', 'mode', estimates(m.gmm_mode, names, S.M_), fv, name);
        rowe('mom', 'std', estimates(m.gmm_std_at_mode, names, S.M_), fv, name);
        rowe('mom', 'Q', m.Q, fv, name);
        rowe('mom', 'model_moments', m.model_moments, fv, name);
        if isfield(m, 'J_test'), rowe('mom', 'J_stat', m.J_test.j_stat, fv, name); end
    end
    fclose(fv); fclose(ft); fclose(fi);
end
fprintf('make_fixtures: done\n');

function [f, info, exit_flag, g, hess] = analytic_objective(x, name, change)
% an objective with the outputs of Dynare's
    f = solvopt_objective(x, name);
    g = objective_gradient(x, name, change);
    info = zeros(4, 1);
    exit_flag = 1;
    hess = [];
end

function o = solvopt_defaults()
% options_.solveopt of default_option_values.m
    o = default_option_values(struct('dname', '', 'fname', ''));
    o = o.solveopt;
end

function x = nudged(x)
% the start of a replay with the perturbation of the measured-noise criterion for run SEARCH_NUDGE (0: none; make_noise.m)
    global SEARCH_NUDGE
    if SEARCH_NUDGE == 0, return, end
    S = 2*(rand(RandStream('mt19937ar', 'Seed', 20261222), numel(x), 4) > 0.5) - 1;
    s = S(:, SEARCH_NUDGE);
    x = x.*(1 + 1e-13*s) + (x == 0).*(1e-13*s);
end

function instrument()
    src = fileread(which('dynare_minimize_objective'));
    call = 'solvopt(start_par_value,func,1,[],[],solveoptoptions);';
    first = strfind(src, call);
    assert(isscalar(first), 'instrument: call not found once');
    start = find(src(1:first) == newline, 1, 'last');       % the line of the call
    line = [src(start+1:first-1) call];
    new = strrep(line, '(start_par_value,func,', '(start_par_value,@(x) gradient_recorder(objective_function, x, varargin{:}),');
    before = ['global SOLVOPT_RUNS SOLVOPT_TRACE; SOLVOPT_TRACE{end+1} = {}; SOLVOPT_RUNS{end+1} = struct(''x0'', start_par_value, ''options'', solveoptoptions); ' ...
              'SOLVOPT_RUNS{end}.arguments = varargin;'];
    after = ['SOLVOPT_RUNS{end}.x = opt_par_values; SOLVOPT_RUNS{end}.fval = fval; SOLVOPT_RUNS{end}.iterations = iterations; ' ...
             'SOLVOPT_RUNS{end}.funcCount = n_f_evals + n_grad_evals - 1; SOLVOPT_RUNS{end}.exitflag = exitflag; SOLVOPT_RUNS{end}.message = message;'];
    fid = fopen('dynare_minimize_objective.m', 'w');
    fwrite(fid, strrep(src, line, [before newline new newline after]));
    fclose(fid);
    clear functions
    rehash
    assert(startsWith(which('dynare_minimize_objective'), pwd), 'the copy is not used');
    assert(contains(which('solvopt'), 'Dynare') && contains(which('analytic_gradient_wrapper'), 'Dynare'), 'the routines are not Dynare''s');
end

function [fv, ft, fi] = start_files(outdir, name, what, stock)
    fids = zeros(1, 3);
    files = {'fixtures', 'Results: case,object,name,values', 'traces', 'Evaluations: case,run,evaluation,kind,info1,info4,value,parameters,gradient', ...
             'info', 'Messages: section,case,kind,value'};
    for k = 1:3
        fids(k) = fopen(fullfile(outdir, [name '_' files{2*k-1} '.csv']), 'w');
        fx('header', fids(k), [what '. ' files{2*k} '.'], 'make_fixtures.m', stock);
    end
    [fv, ft, fi] = deal(fids(1), fids(2), fids(3));
end

function c = read_cases(file)
% the fields of each line of a list of cases, in a row of cells
    c = {};
    only = strsplit(getenv('ONLY'), ',');
    for l = strsplit(strtrim(fileread(file)), newline)
        if startsWith(l{1}, '#'), continue, end
        f = strsplit(strtrim(l{1}), '|', 'CollapseDelimiters', false);
        if isempty(only{1}) || ismember(f{1}, only), c{end+1} = f; end %#ok<AGROW>
    end
end

function write_mod(name, text)
    fid = fopen([name '.mod'], 'w');
    fwrite(fid, text);
    fclose(fid);
end

function [failed, printed] = run_case(name, args, fi, section)
    global SOLVOPT_RUNS SOLVOPT_TRACE OSR_RUNS
    OSR_RUNS = {};   % (for make_noise.m)
    SOLVOPT_RUNS = {};
    SOLVOPT_TRACE = {};
    failed = false;
    printed = '';
    fprintf('\n##### case %s\n', name);
    lastwarn('');
    t0 = tic;
    command = sprintf('dynare(%s);', strjoin(cellfun(@(a) ['''' a ''''], [{name} args {'noclearall', 'nolog', 'nograph'}], 'UniformOutput', false), ', '));
    try
        printed = evalin('base', ['evalc(''' strrep(command, '''', '''''') ''')']);
        fprintf('%s', printed);
    catch ME
        failed = true;
        fprintf(fi, '%s,%s,message,%s\n', section, name, strtrim(regexprep(ME.message, '[\s,]+', ' ')));
        fprintf('##### failed: %s\n', ME.message);
    end
    fprintf('##### %s: %.1f s\n', name, toc(t0));
    fprintf(fi, '%s,%s,failed,%d\n', section, name, failed);
    fprintf(fi, '%s,%s,lastwarn,%s\n', section, name, strtrim(regexprep(lastwarn, '[\s,]+', ' ')));
end

function write_runs(name, fv, ft, fi, section, moments)
    global SOLVOPT_RUNS SOLVOPT_TRACE
    for r = 1:numel(SOLVOPT_RUNS)
        R = SOLVOPT_RUNS{r};
        run = sprintf('run%d', r);
        o = R.options;
        rowe(run, 'options', [o.TolX o.TolFun o.MaxIter o.SpaceDilation o.LBGradientStep o.verbosity], fv, name);
        rowe(run, 'x0', R.x0, fv, name);
        if moments
            % the arguments of mom.objective_function: the data's moments, the weighting matrix, the bounds
            rowe(run, 'Sw', R.arguments{2}.Sw, fv, name);
            rowe(run, 'data_moments', R.arguments{1}, fv, name);
            rowe(run, 'lb', R.arguments{7}.lb, fv, name);
            rowe(run, 'ub', R.arguments{7}.ub, fv, name);
        end
        if ~isfield(R, 'x'), continue, end
        for q = {'x', 'fval', 'iterations', 'funcCount', 'exitflag'}, rowe(run, q{1}, double(R.(q{1})), fv, name); end
        fprintf(fi, '%s,%s,%s_message,%s\n', section, name, run, R.message);
        write_trace(ft, sprintf('%s,%d', name, r), SOLVOPT_TRACE{r});
    end
end

function write_trace(ft, prefix, T)
    for e = 1:numel(T), fx('row', ft, sprintf('%s,%d', prefix, e), T{e}); end
end

function rowe(object, var, value, fv, name)
    fx('row', fv, sprintf('%s,%s,%s', name, object, var), value);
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
