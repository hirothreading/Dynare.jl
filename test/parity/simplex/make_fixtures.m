% MATLAB Dynare 7.2 reference fixtures for the simplex optimizer (README.md). Run through run_matlab.sh, in a temporary folder, on
% the stock Dynare 7.2 files; no expected value is typed in. SECTIONS (environment): replays, osr, estimation (default: all);
% ONLY: names of cases.
%
% To record the searches of osr and estimation, optimization/dynare_minimize_objective.m is copied into the temporary folder with
% changed lines around the call of simplex_optimization_routine: the objective goes through simplex_recorder.m, which stores
% every evaluation, and the start, options and results of the call are kept. The routine itself is Dynare's.
%
% Output (OUT_DIR), ragged rows without header, values in %.17g:
%   replays.csv         case,quantity,values: x0, x, fval, exitflag, iterations, funcCount
%   replay_traces.csv   case,evaluation,info1,info4,exit flag,value,x: the evaluations, in order
%   replay_output.txt   what the routine prints with verbosity = 2 in the cases with the flag o (after a line '=== case')
%   osr_fixtures.csv    case,object,name,values: the state left by the commands; run<k>,<field>: the k-th search
%   osr_traces.csv      case,run,evaluation,info1,info4,exit flag,value,x
%   est_fixtures.csv, est_traces.csv: the same for estimation
%   replay_info.csv, osr_info.csv, est_info.csv   section,case,kind,value: failed, message, exit messages, warnings, orders
stock = use_stock_dynare72();
outdir = getenv('OUT_DIR');
sections = strsplit(getenv('SECTIONS'), ',');
if isempty(sections{1}), sections = {'replays', 'osr', 'estimation'}; end
global M_ oo_ options_ SIMPLEX_TRACE SIMPLEX_LIMIT SIMPLEX_RUNS
SIMPLEX_LIMIT = [];
instrument();
default = simplex_defaults();

if ismember('replays', sections)
    fv = start_file(outdir, 'replays.csv', 'Results of simplex_optimization_routine.m on the cases of replays.txt: case,quantity,values.', stock);
    ft = start_file(outdir, 'replay_traces.csv', 'Evaluations of simplex_optimization_routine.m on the cases of replays.txt: case,evaluation,info1,info4,exit flag,value,parameters.', stock);
    fo = start_file(outdir, 'replay_output.txt', 'What simplex_optimization_routine.m prints with verbosity = 2 on the cases of replays.txt.', stock);
    for c = read_cases('replays.txt')
        [name, objective, start, flags, opts] = deal(c{1}{:});
        o = default;
        for e = strsplit(opts, ';')
            if isempty(e{1}), continue, end
            kv = strsplit(e{1}, '=');
            path = strsplit(kv{1}, '.');
            o = setfield(o, path{:}, str2double(kv{2})); %#ok<SFLD>
        end
        x0 = str2double(strsplit(start))';
        names = arrayfun(@(k) sprintf('x%d', k), 1:numel(x0), 'UniformOutput', false)';
        SIMPLEX_TRACE = {[]};
        rng(0, 'twister');
        f = @(x, varargin) simplex_recorder(@simplex_objective, x, objective);
        before = rng;
        [printed, x, fval, exitflag, iterations, funcCount, message] = evalc('simplex_optimization_routine(f, x0, o, names)');
        fprintf('%s: %d iterations, %d evaluations, f = %.17g, exit flag %d, %s\n', name, iterations, funcCount, fval, exitflag, message);
        q = {'x0', x0; 'x', x; 'fval', fval; 'exitflag', exitflag; 'iterations', iterations; 'funcCount', funcCount; ...
             'rand_used', ~isequal(before.State, getfield(rng, 'State'))}; %#ok<GFLD>
        for k = 1:size(q, 1), fx('row', fv, [name ',' q{k, 1}], double(q{k, 2})); end
        write_trace(ft, name, SIMPLEX_TRACE{1});
        if any(flags == 'o'), fprintf(fo, '=== %s\n%s', name, printed); end
    end
    % a zero element with no solution at its step: the search doesn't end; it is stopped after 2000 evaluations
    SIMPLEX_TRACE = {[]};
    SIMPLEX_LIMIT = 2000;
    try
        simplex_optimization_routine(@(x, varargin) simplex_recorder(@simplex_objective, x, 'zero_wall'), [2; 0], default, {'x1'; 'x2'});
        error('make_fixtures: the search with a zero element ended');
    catch ME
        assert(strcmp(ME.message, 'simplex_recorder: limit'), ME.message);
    end
    SIMPLEX_LIMIT = [];
    fx('row', fv, 'zero_wall,evaluations', size(SIMPLEX_TRACE{1}, 1));
    fx('row', fv, 'zero_wall,distinct_points', size(unique(SIMPLEX_TRACE{1}(:, 5:end), 'rows'), 1));
    fx('row', fv, 'zero_wall,last_point', SIMPLEX_TRACE{1}(end, 5:end));
    % an initial point without solution
    try
        simplex_optimization_routine(@(x, varargin) simplex_objective(x, 'wall_inf'), [2; 0], default, {'x1'; 'x2'});
        error('make_fixtures: no error');
    catch ME
        fi = start_file(outdir, 'replay_info.csv', 'The message for an initial point without solution.', stock);
        fprintf(fi, 'replays,no_start,message,%s\n', ME.message);
        fclose(fi);
    end
    fclose(fv); fclose(ft); fclose(fo);
end

if ismember('osr', sections)
    fv = start_file(outdir, 'osr_fixtures.csv', 'Results of osr with opt_algo = 8: case,object,name,values.', stock);
    ft = start_file(outdir, 'osr_traces.csv', 'Evaluations of osr.objective by the simplex: case,run,evaluation,info1,info4,exit flag,value,parameters.', stock);
    fi = start_file(outdir, 'osr_info.csv', 'Information on the osr runs: osr,case,kind,value.', stock);
    for c = read_cases('cases.txt')
        [name, model, defines, flags, commands] = deal(c{1}{:});
        write_mod(name, [fileread([model '.mod']) newline commands newline]);
        args = strsplit(strtrim(defines));
        args = args(~cellfun(@isempty, args));
        fx('clear');
        clear lyapunov_symm dyn_first_order_solver   % their persistent variables
        global M_ oo_ options_ %#ok<REDEFGL>
        failed = run_case(name, args, fi, 'osr');
        write_runs(name, flags, fv, ft, fi, 'osr');
        if failed, continue, end
        fprintf(fi, 'osr,%s,order,%d\n', name, options_.order);
        fprintf(fi, 'osr,%s,optim_message,%s\n', name, oo_.osr.optimization_info.message);
        rowe('osr', 'objective_function', oo_.osr.objective_function, fv, name);
        rowe('osr', 'error_indicator', oo_.osr.error_indicator, fv, name);
        for q = {'iterations', 'funcCount', 'exitflag'}, rowe('osr', q{1}, oo_.osr.optimization_info.(q{1}), fv, name); end
        for q = fieldnames(oo_.osr.optim_params)', rowe('optim_param', q{1}, oo_.osr.optim_params.(q{1}), fv, name); end
        for i = 1:M_.param_nbr, rowe('param', M_.param_names{i}, M_.params(i), fv, name); end
        kept = M_.endo_names;
        if startsWith(name, 'union'), kept = {'pi_A_Hat', 'c_A_Gap', 'g_B_Gap', 'tt_B_Gap', 'p_A_Hat', 'Kdebt_B'}; end
        dr = oo_.dr;
        states = M_.endo_names(dr.order_var(M_.nstatic+(1:M_.nspred)));
        for i = find(ismember(M_.endo_names, kept))'
            rowe('dr_ys', M_.endo_names{i}, dr.ys(i), fv, name);
            for j = 1:M_.nspred, rowe('ghx', [M_.endo_names{i} ':' states{j}], dr.ghx(dr.inv_order_var(i), j), fv, name); end
            for j = 1:M_.exo_nbr, rowe('ghu', [M_.endo_names{i} ':' M_.exo_names{j}], dr.ghu(dr.inv_order_var(i), j), fv, name); end
        end
        for i = find(ismember(oo_.var_list, kept))'
            rowe('mean', oo_.var_list{i}, oo_.mean(i), fv, name);
            rowe('variance', oo_.var_list{i}, oo_.var(i, i), fv, name);
        end
        if isfield(oo_, 'planner_objective_value')
            rowe('welfare', 'unconditional', oo_.planner_objective_value.unconditional, fv, name);
            rowe('welfare', 'conditional', oo_.planner_objective_value.conditional, fv, name);
        end
    end
    fclose(fv); fclose(ft); fclose(fi);
end

if ismember('estimation', sections)
    fv = start_file(outdir, 'est_fixtures.csv', 'Results of estimation with mode_compute = 8: case,object,name,values.', stock);
    ft = start_file(outdir, 'est_traces.csv', 'Evaluations of dsge_likelihood.m by the simplex: case,run,evaluation,info1,info4,exit flag,value,parameters.', stock);
    fi = start_file(outdir, 'est_info.csv', 'Information on the estimation runs: estimation,case,kind,value.', stock);
    for c = read_cases('est_cases.txt')
        [name, model, flags, opts] = deal(c{1}{:});
        write_mod(name, [fileread([model '.mod']) newline 'estimation(' opts ', mh_replic=0, plot_priors=0, nograph);' newline]);
        fx('clear');
        global M_ oo_ options_ estim_params_ bayestopt_ %#ok<REDEFGL>
        failed = run_case(name, {}, fi, 'estimation');
        write_runs(name, flags, fv, ft, fi, 'estimation');
        if failed, continue, end
        o = oo_.posterior.optimization;
        m = load(fullfile(name, 'Output', [name '_mode.mat']));
        fprintf(fi, 'estimation,%s,optim_message,%s\n', name, o.optimization_info.message);
        fprintf(fi, 'estimation,%s,parameters,%s\n', name, strjoin(m.parameter_names(:)', ' '));
        for q = {'iterations', 'funcCount', 'exitflag'}, rowe('info', q{1}, o.optimization_info.(q{1}), fv, name); end
        rowe('mode', 'x', o.mode, fv, name);
        rowe('mode', 'log_density', o.log_density, fv, name);
        rowe('mode', 'fval', m.fval, fv, name);
        rowe('mode', 'hh', m.hh, fv, name);
        rowe('mode', 'Variance', o.Variance, fv, name);
        rowe('mode', 'laplace', oo_.MarginalDensity.LaplaceApproximation, fv, name);
    end
    fclose(fv); fclose(ft); fclose(fi);
end
fprintf('make_fixtures: done\n');

function o = simplex_defaults()
% options_.simplex of default_option_values.m
    o = default_option_values(struct('dname', '', 'fname', ''));
    o = o.simplex;
end

function instrument()
    src = fileread(which('dynare_minimize_objective'));
    call = ['[opt_par_values,fval,exitflag,iterations,funcCount,message] = ...' newline ...
            '        simplex_optimization_routine(objective_function,start_par_value,simplexOptions,parameter_names,varargin{:});'];
    assert(numel(strfind(src, call)) == 1, 'instrument: call not found');
    new = strrep(call, 'simplex_optimization_routine(objective_function,', 'simplex_optimization_routine(@(x, varargin) simplex_recorder(objective_function, x, varargin{:}),');
    before = 'global SIMPLEX_RUNS SIMPLEX_TRACE; SIMPLEX_TRACE{end+1} = []; SIMPLEX_RUNS{end+1} = struct(''x0'', start_par_value, ''options'', simplexOptions);';
    after = ['SIMPLEX_RUNS{end}.x = opt_par_values; SIMPLEX_RUNS{end}.fval = fval; SIMPLEX_RUNS{end}.iterations = iterations; ' ...
             'SIMPLEX_RUNS{end}.funcCount = funcCount; SIMPLEX_RUNS{end}.exitflag = exitflag; SIMPLEX_RUNS{end}.message = message;'];
    fid = fopen('dynare_minimize_objective.m', 'w');
    fwrite(fid, strrep(src, call, [before newline new newline after]));
    fclose(fid);
    clear functions
    rehash
    assert(startsWith(which('dynare_minimize_objective'), pwd), 'the copy is not used');
    assert(contains(which('simplex_optimization_routine'), 'Dynare'), 'the routine is not Dynare''s');
end

function fid = start_file(outdir, name, what, stock)
    fid = fopen(fullfile(outdir, name), 'w');
    fx('header', fid, what, 'make_fixtures.m', stock);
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

function failed = run_case(name, args, fi, section)
    global SIMPLEX_RUNS SIMPLEX_TRACE OSR_RUNS
    OSR_RUNS = {};   % (for make_noise.m)
    SIMPLEX_RUNS = {};
    SIMPLEX_TRACE = {};
    failed = false;
    fprintf('\n##### case %s\n', name);
    lastwarn('');
    t0 = tic;
    try
        evalin('base', sprintf('dynare(%s);', strjoin(cellfun(@(a) ['''' a ''''], [{name} args {'noclearall', 'nolog', 'nograph'}], 'UniformOutput', false), ', ')));
    catch ME
        failed = true;
        fprintf(fi, '%s,%s,message,%s\n', section, name, strtrim(regexprep(ME.message, '[\s,]+', ' ')));
        fprintf('##### failed: %s\n', ME.message);
    end
    fprintf('##### %s: %.1f s\n', name, toc(t0));
    fprintf(fi, '%s,%s,failed,%d\n', section, name, failed);
    fprintf(fi, '%s,%s,lastwarn,%s\n', section, name, strtrim(regexprep(lastwarn, '[\s,]+', ' ')));
end

function write_runs(name, flags, fv, ft, fi, section)
    global SIMPLEX_RUNS SIMPLEX_TRACE
    for r = 1:numel(SIMPLEX_RUNS)
        R = SIMPLEX_RUNS{r};
        run = sprintf('run%d', r);
        o = R.options;
        if isempty(o.maxfcall), o.maxfcall = NaN; end
        rowe(run, 'options', [o.tolerance.x o.tolerance.f o.maxiter o.maxfcallfactor o.maxfcall o.delta_factor o.verbosity], fv, name);
        rowe(run, 'x0', R.x0, fv, name);
        if ~isfield(R, 'x'), continue, end
        for q = {'x', 'fval', 'iterations', 'funcCount', 'exitflag'}, rowe(run, q{1}, double(R.(q{1})), fv, name); end
        rowe(run, 'infeasible', nnz(SIMPLEX_TRACE{r}(:, 1)), fv, name);
        fprintf(fi, '%s,%s,%s_message,%s\n', section, name, run, R.message);
        if ~any(flags == 'n'), write_trace(ft, sprintf('%s,%d', name, r), SIMPLEX_TRACE{r}); end
    end
end

function write_trace(ft, prefix, T)
    for e = 1:size(T, 1), fx('row', ft, sprintf('%s,%d', prefix, e), T(e, :)); end
end

function rowe(object, var, value, fv, name)
    fx('row', fv, sprintf('%s,%s,%s', name, object, var), value);
end
