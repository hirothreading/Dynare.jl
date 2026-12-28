% MATLAB Dynare 7.2 reference fixtures for simulated annealing (README.md). Run through run_matlab.sh, in a temporary folder, on the stock
% Dynare 7.2 files; no expected value is typed in. SECTIONS (environment): replays, osr, estimation (default: all); ONLY: names of cases.
%
% To record the searches of osr and estimation, optimization/dynare_minimize_objective.m is copied into the temporary folder with changed lines
% around the call of simulated_annealing: the objective goes through annealing_recorder.m, which stores every evaluation, and the start,
% bounds, options and results of the call are kept. The routine itself is Dynare's.
%
% Output (OUT_DIR), ragged rows without header, values in %.17g:
%   replays.csv         case,quantity,values: x0, x, fval, exitflag, accepted, evaluations, out_of_bounds, temperature, step_length;
%                       first_rand, next_rand: the uniform number that the stream gives before (without moving it) and after the search
%   replay_points.csv   case,evaluation,info1,info4,value,x: the evaluations 1 to 40, then one of 41, and the last one
%   replay_output.txt   what the routine prints in the cases with the flag o (after a line '=== case')
%   osr_fixtures.csv    case,object,name,values: the state left by the commands; run<k>,<field>: the k-th search
%   osr_points.csv      case,run,evaluation,info1,info4,value,x
%   est_fixtures.csv, est_points.csv: the same for estimation
%   replay_info.csv, osr_info.csv, est_info.csv   section,case,kind,value: failed, message, exit messages, warnings, orders
stock = use_stock_dynare72();
outdir = getenv('OUT_DIR');
sections = strsplit(getenv('SECTIONS'), ',');
if isempty(sections{1}), sections = {'replays', 'osr', 'estimation'}; end
global M_ oo_ options_ SA_TRACE SA_INFO SA_COUNT SA_RUNS SEARCH_NUDGE
if isempty(SEARCH_NUDGE), SEARCH_NUDGE = 0; end   % 1 to 4 in the runs of make_noise.m
instrument();
default = annealing_defaults();

if ismember('replays', sections)
    fv = start_file(outdir, 'replays.csv', 'Results of simulated_annealing.m on the cases of replays.txt: case,quantity,values.', stock);
    ft = start_file(outdir, 'replay_points.csv', 'Some evaluations of simulated_annealing.m on the cases of replays.txt: case,evaluation,info1,info4,value,parameters.', stock);
    fo = start_file(outdir, 'replay_output.txt', 'What simulated_annealing.m prints on the cases of replays.txt.', stock);
    fi = start_file(outdir, 'replay_info.csv', 'The messages of simulated_annealing.m on the cases of replays.txt: replays,case,kind,value.', stock);
    SA_INFO = false;
    for c = read_cases('replays.txt')
        [name, objective, start, lower, upper, flags, opts] = deal(c{1}{:});
        o = default;
        o.verbosity = 0;
        for e = strsplit(opts, ';')
            if isempty(e{1}), continue, end
            kv = strsplit(e{1}, '=');
            assert(isfield(o, kv{1}));
            o.(kv{1}) = str2double(kv{2});
        end
        x0 = nudged(str2double(strsplit(start))');
        [lb, ub] = deal(str2double(strsplit(lower))', str2double(strsplit(upper))');
        x0 = min(max(x0, lb), ub);      % (the nudge of make_noise.m)
        o.initial_step_length = o.initial_step_length*ones(numel(x0), 1);
        o.step_length_c = o.step_length_c*ones(numel(x0), 1);
        SA_TRACE = {[]};
        SA_COUNT = 0;
        rng(0, 'twister');
        first = rand; rng(0, 'twister');
        f = @(x, varargin) annealing_recorder(@annealing_objective, x, objective);
        [printed, x, fval, exitflag, accepted, evaluations, out, t, vm, message] = evalc('simulated_annealing(f, x0, o, lb, ub)');
        fprintf('%-20s %6d evaluations, f = %.17g, exit flag %d, %s\n', name, evaluations, fval, exitflag, message);
        assert(evaluations == SA_COUNT);
        q = {'x0', x0; 'x', x; 'fval', fval; 'exitflag', exitflag; 'accepted', accepted; 'evaluations', evaluations; 'out_of_bounds', out; ...
             'temperature', t; 'step_length', vm; 'first_rand', first; 'next_rand', rand};
        for k = 1:size(q, 1), fx('row', fv, [name ',' q{k, 1}], double(q{k, 2})); end
        fprintf(fi, 'replays,%s,message,%s\n', name, message);
        write_points(ft, name, SA_TRACE{1}(1:SA_COUNT, :));
        if any(flags == 'o'), fprintf(fo, '=== %s\n%s', name, printed); end
    end
    fclose(fv); fclose(ft); fclose(fo); fclose(fi);
end
SA_INFO = true;

if ismember('osr', sections)
    fv = start_file(outdir, 'osr_fixtures.csv', 'Results of osr with opt_algo = 2: case,object,name,values.', stock);
    ft = start_file(outdir, 'osr_points.csv', 'Some evaluations of osr.objective by simulated annealing: case,run,evaluation,info1,info4,value,parameters.', stock);
    fi = start_file(outdir, 'osr_info.csv', 'Information on the osr runs: osr,case,kind,value.', stock);
    for c = read_cases('cases.txt')
        [name, model, defines, flags, commands] = deal(c{1}{:});
        write_mod(name, [fileread([model '.mod']) newline strrep(commands, '\n', newline) newline]);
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
    fv = start_file(outdir, 'est_fixtures.csv', 'Results of estimation with mode_compute = 2: case,object,name,values.', stock);
    ft = start_file(outdir, 'est_points.csv', 'Some evaluations of dsge_likelihood.m by simulated annealing: case,run,evaluation,info1,info4,value,parameters.', stock);
    fi = start_file(outdir, 'est_info.csv', 'Information on the estimation runs: estimation,case,kind,value.', stock);
    for c = read_cases('est_cases.txt')
        [name, model, flags, opts] = deal(c{1}{:});
        command = ['estimation(' opts ', mh_replic=0, plot_priors=0, nograph);' newline];
        if any(flags == '2'), command = [command command]; end   % the command twice
        write_mod(name, [fileread([model '.mod']) newline command]);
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

function o = annealing_defaults()
% options_.saopt of default_option_values.m
    o = default_option_values(struct('dname', '', 'fname', ''));
    o = o.saopt;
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
    call = ['[opt_par_values, fval, exitflag, n_accepted_draws, n_total_draws, n_out_of_bounds_draws, ~, ~, message] = ...' newline ...
            '        simulated_annealing(objective_function,start_par_value,sa_options,LB,UB,varargin{:});'];
    assert(numel(strfind(src, call)) == 1, 'instrument: call not found');
    new = strrep(call, 'simulated_annealing(objective_function,', 'simulated_annealing(@(x, varargin) annealing_recorder(objective_function, x, varargin{:}),');
    new = strrep(new, '~, ~, message]', 'sa_temperature, sa_step, message]');
    before = ['global SA_RUNS SA_TRACE SA_COUNT; SA_TRACE{end+1} = []; SA_COUNT = 0; sa_state = rng; ' ...
              'SA_RUNS{end+1} = struct(''x0'', start_par_value, ''options'', sa_options, ''LB'', LB, ''UB'', UB, ''first_rand'', rand); rng(sa_state);'];
    after = ['SA_RUNS{end}.x = opt_par_values; SA_RUNS{end}.fval = fval; SA_RUNS{end}.accepted = n_accepted_draws; ' ...
             'SA_RUNS{end}.funcCount = n_total_draws; SA_RUNS{end}.out_of_bounds = n_out_of_bounds_draws; SA_RUNS{end}.exitflag = exitflag; ' ...
             'SA_RUNS{end}.message = message; SA_RUNS{end}.temperature = sa_temperature; SA_RUNS{end}.step_length = sa_step; SA_TRACE{end} = SA_TRACE{end}(1:SA_COUNT, :); sa_state = rng; SA_RUNS{end}.next_rand = rand; rng(sa_state);'];
    fid = fopen('dynare_minimize_objective.m', 'w');
    fwrite(fid, strrep(src, call, [before newline new newline after]));
    fclose(fid);
    clear functions
    rehash
    assert(startsWith(which('dynare_minimize_objective'), pwd), 'the copy is not used');
    assert(contains(which('simulated_annealing'), 'Dynare'), 'the routine is not Dynare''s');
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
    global SA_RUNS SA_TRACE OSR_RUNS
    OSR_RUNS = {};   % (for make_noise.m)
    SA_RUNS = {};
    SA_TRACE = {};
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
    global SA_RUNS SA_TRACE
    for r = 1:numel(SA_RUNS)
        R = SA_RUNS{r};
        run = sprintf('run%d', r);
        o = R.options;
        rowe(run, 'options', [o.neps o.rt o.MaxIter o.TolFun o.initial_temperature o.ns o.nt o.verbosity], fv, name);
        rowe(run, 'step_options', [o.initial_step_length; o.step_length_c], fv, name);
        for q = {'x0', 'LB', 'UB', 'first_rand'}, rowe(run, q{1}, R.(q{1}), fv, name); end
        if ~isfield(R, 'x'), continue, end
        for q = {'x', 'fval', 'accepted', 'funcCount', 'out_of_bounds', 'exitflag', 'temperature', 'step_length', 'next_rand'}, rowe(run, q{1}, double(R.(q{1})), fv, name); end
        rowe(run, 'infeasible', nnz(SA_TRACE{r}(:, 1)), fv, name);
        fprintf(fi, '%s,%s,%s_message,%s\n', section, name, run, R.message);
        write_points(ft, sprintf('%s,%d', name, r), SA_TRACE{r});
    end
end

function write_points(ft, prefix, T)
    n = size(T, 1);
    for e = unique([1:min(40, n), 41:41:n, n]), fx('row', ft, sprintf('%s,%d', prefix, e), T(e, :)); end
end

function rowe(object, var, value, fv, name)
    fx('row', fv, sprintf('%s,%s,%s', name, object, var), value);
end
