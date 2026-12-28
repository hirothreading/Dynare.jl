% MATLAB Dynare 7.2 reference fixtures for SolvOpt (README.md). Run through run_matlab.sh, in a temporary folder, on the stock Dynare 7.2
% files; no expected value is typed in. SECTIONS (environment): replays, osr, estimation (default: all); ONLY: names of cases.
%
% To record the searches of osr and estimation, optimization/dynare_minimize_objective.m is copied into the temporary folder with changed lines
% around the call of solvopt: the objective goes through solvopt_recorder.m, which stores every evaluation, and the start, options and
% results of the call are kept. The routine itself is Dynare's.
%
% Output (OUT_DIR), ragged rows without header, values in %.17g:
%   replays.csv         case,quantity,values: x0, x, fval, exitflag (solvopt.m's: the number of iterations when positive), iterations, evaluations
%   replay_traces.csv   case,evaluation,info1,info4,value,x: the evaluations, in order
%   replay_output.txt   what the routine prints in the cases with the flag o (after a line '=== case')
%   osr_fixtures.csv    case,object,name,values: the state left by the commands; run<k>,<field>: the k-th search
%   osr_traces.csv      case,run,evaluation,info1,info4,value,x
%   est_fixtures.csv, est_traces.csv: the same for estimation
%   replay_info.csv, osr_info.csv, est_info.csv   section,case,kind,value: failed, message, exit messages, warnings, orders
stock = use_stock_dynare72();
outdir = getenv('OUT_DIR');
sections = strsplit(getenv('SECTIONS'), ',');
if isempty(sections{1}), sections = {'replays', 'osr', 'estimation'}; end
global M_ oo_ options_ SOLVOPT_TRACE SOLVOPT_INFO SOLVOPT_RUNS SEARCH_NUDGE
if isempty(SEARCH_NUDGE), SEARCH_NUDGE = 0; end   % 1 to 4 in the runs of make_noise.m
instrument();
default = solvopt_defaults();

if ismember('replays', sections)
    fv = start_file(outdir, 'replays.csv', 'Results of solvopt.m on the cases of replays.txt: case,quantity,values.', stock);
    ft = start_file(outdir, 'replay_traces.csv', 'Evaluations of solvopt.m on the cases of replays.txt: case,evaluation,info1,info4,value,parameters.', stock);
    fo = start_file(outdir, 'replay_output.txt', 'What solvopt.m prints on the cases of replays.txt.', stock);
    fi = start_file(outdir, 'replay_info.csv', 'The messages of solvopt.m on the cases of replays.txt: replays,case,kind,value.', stock);
    SOLVOPT_INFO = false;
    for c = read_cases('replays.txt')
        [name, objective, start, flags, opts] = deal(c{1}{:});
        o = default;
        for e = strsplit(opts, ';')
            if isempty(e{1}), continue, end
            kv = strsplit(e{1}, '=');
            assert(isfield(o, kv{1}));
            o.(kv{1}) = str2double(kv{2});
        end
        x0 = nudged(str2double(strsplit(start))');
        SOLVOPT_TRACE = {[]};
        f = @(x, varargin) solvopt_recorder(@solvopt_objective, x, objective);
        [printed, x, fval, exitflag, n_f, n_g, ~, ~, iterations, message] = evalc('solvopt(x0, f, [], [], [], o)');
        fprintf('%-20s %4d iterations, %5d evaluations, f = %.17g, exit flag %d, %s\n', name, iterations, n_f + n_g, fval, exitflag, message);
        q = {'x0', x0; 'x', x; 'fval', fval; 'exitflag', exitflag; 'iterations', iterations; 'evaluations', n_f + n_g};
        for k = 1:size(q, 1), fx('row', fv, [name ',' q{k, 1}], double(q{k, 2})); end
        fprintf(fi, 'replays,%s,message,%s\n', name, message);
        write_trace(ft, name, SOLVOPT_TRACE{1});
        if any(flags == 'o'), fprintf(fo, '=== %s\n%s', name, printed); end
    end
    % one parameter: the message that the routine prints
    printed = evalc('try, [x, fval] = solvopt(1, @(x) x^2, [], [], [], default); catch ME, fprintf(''%s'', ME.message); end');
    fprintf(fi, 'replays,one_param,printed,%s\n', strtrim(regexprep(printed, '[\s,]+', ' ')));
    fclose(fv); fclose(ft); fclose(fo); fclose(fi);
end
SOLVOPT_INFO = true;

if ismember('osr', sections)
    fv = start_file(outdir, 'osr_fixtures.csv', 'Results of osr with opt_algo = 101: case,object,name,values.', stock);
    ft = start_file(outdir, 'osr_traces.csv', 'Evaluations of osr.objective by SolvOpt: case,run,evaluation,info1,info4,value,parameters.', stock);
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
    fv = start_file(outdir, 'est_fixtures.csv', 'Results of estimation with mode_compute = 101: case,object,name,values.', stock);
    ft = start_file(outdir, 'est_traces.csv', 'Evaluations of dsge_likelihood.m by SolvOpt: case,run,evaluation,info1,info4,value,parameters.', stock);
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
    call = 'solvopt(start_par_value,objective_function,[],[],[],solveoptoptions,varargin{:});';
    assert(numel(strfind(src, call)) == 1, 'instrument: call not found');
    first = strfind(src, call);
    start = find(src(1:first) == newline, 1, 'last');       % the line of the call
    line = [src(start+1:first-1) call];
    new = strrep(line, 'objective_function,', '@(x, varargin) solvopt_recorder(objective_function, x, varargin{:}),');
    before = 'global SOLVOPT_RUNS SOLVOPT_TRACE; SOLVOPT_TRACE{end+1} = []; SOLVOPT_RUNS{end+1} = struct(''x0'', start_par_value, ''options'', solveoptoptions);';
    after = ['SOLVOPT_RUNS{end}.x = opt_par_values; SOLVOPT_RUNS{end}.fval = fval; SOLVOPT_RUNS{end}.iterations = iterations; ' ...
             'SOLVOPT_RUNS{end}.funcCount = n_f_evals + n_grad_evals; SOLVOPT_RUNS{end}.exitflag = exitflag; SOLVOPT_RUNS{end}.message = message;'];
    fid = fopen('dynare_minimize_objective.m', 'w');
    fwrite(fid, strrep(src, line, [before newline new newline after]));
    fclose(fid);
    clear functions
    rehash
    assert(startsWith(which('dynare_minimize_objective'), pwd), 'the copy is not used');
    assert(contains(which('solvopt'), 'Dynare'), 'the routine is not Dynare''s');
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
    global SOLVOPT_RUNS SOLVOPT_TRACE OSR_RUNS
    OSR_RUNS = {};   % (for make_noise.m)
    SOLVOPT_RUNS = {};
    SOLVOPT_TRACE = {};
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
    global SOLVOPT_RUNS SOLVOPT_TRACE
    for r = 1:numel(SOLVOPT_RUNS)
        R = SOLVOPT_RUNS{r};
        run = sprintf('run%d', r);
        o = R.options;
        rowe(run, 'options', [o.TolX o.TolFun o.MaxIter o.SpaceDilation o.LBGradientStep o.verbosity], fv, name);
        rowe(run, 'x0', R.x0, fv, name);
        if ~isfield(R, 'x'), continue, end
        for q = {'x', 'fval', 'iterations', 'funcCount', 'exitflag'}, rowe(run, q{1}, double(R.(q{1})), fv, name); end
        rowe(run, 'infeasible', nnz(SOLVOPT_TRACE{r}(:, 1)), fv, name);
        fprintf(fi, '%s,%s,%s_message,%s\n', section, name, run, R.message);
        if ~any(flags == 'n'), write_trace(ft, sprintf('%s,%d', name, r), SOLVOPT_TRACE{r}); end
    end
end

function write_trace(ft, prefix, T)
    for e = 1:size(T, 1), fx('row', ft, sprintf('%s,%d', prefix, e), T(e, :)); end
end

function rowe(object, var, value, fv, name)
    fx('row', fv, sprintf('%s,%s,%s', name, object, var), value);
end
