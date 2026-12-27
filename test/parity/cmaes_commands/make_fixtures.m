% MATLAB Dynare 7.2 reference fixtures for osr with opt_algo = 9 and estimation with mode_compute = 9 (README.md). Run through
% run_matlab.sh, in a temporary folder, on the stock Dynare 7.2 files; no expected value is typed in. SECTIONS (environment): osr,
% estimation (default: both); ONLY: names of cases.
%
% Every case runs twice with dynare(), which sets the seed of the random numbers each time: with the installed cmaes.m, then with a copy
% that has added lines which only store values (cmaes_copy.m, cmaes_recorder.m). The two must give the same bits.
%
% Output (OUT_DIR), ragged rows without header, values in %.17g:
%   osr_fixtures.csv      case,object,name,values: the state left by the commands; run<k>,<field>: the k-th search (start, bounds, options)
%   osr_generations.csv   case,run,generation,counteval,countevalNaN,sigma,best raw value,best value with the penalty of the bounds,best value so
%                         far,xmean (N),diag(C) (N),weights of the bounds (N; 0 without bounds)
%   osr_draws.csv         case,run,call,B*z (N): the draws of the search in the coordinates of the parameters (../cmaes/README.md)
%   est_fixtures.csv, est_generations.csv, est_draws.csv: the same for estimation
%   osr_info.csv, est_info.csv   case,kind,value: failed, message, optim_message, lastwarn, parameters
stock = use_stock_dynare72();
outdir = getenv('OUT_DIR');
sections = strsplit(getenv('SECTIONS'), ',');
if isempty(sections{1}), sections = {'osr', 'estimation'}; end
global M_ oo_ options_ CMAES_RUNS CMAES_CASE CMAES_NUDGE
if isempty(CMAES_NUDGE), CMAES_NUDGE = -1; end    % 0 to 4 in the runs of make_noise.m: only the copy, on recorded draws
passes = [0 1];
if CMAES_NUDGE >= 0, passes = 2; end

for section = sections
    osr_ = strcmp(section{1}, 'osr');
    if osr_
        prefix = 'osr'; cases = read_cases('cases.txt'); what = 'osr with opt_algo = 9';
    else
        prefix = 'est'; cases = read_cases('est_cases.txt'); what = 'estimation with mode_compute = 9';
    end
    fv = start_file(outdir, [prefix '_fixtures.csv'], ['Results of ' what ': case,object,name,values.'], stock);
    fg = start_file(outdir, [prefix '_generations.csv'], ['State of cmaes at the end of each generation, ' what ': case,run,generation,counteval,countevalNaN,sigma,raw,sel,bestever,xmean,diagC,weights.'], stock);
    fd = start_file(outdir, [prefix '_draws.csv'], ['Draws of cmaes in the coordinates of the parameters, ' what ': case,run,call,B*z.'], stock);
    fi = start_file(outdir, [prefix '_info.csv'], ['Information on the runs of ' what ': case,kind,value.'], stock);
    ends = cell(1, numel(cases));
    for pass = passes
        cmaes_copy(pass);
        for k = 1:numel(cases)
            c = cases{k};
            name = c{1};
            args = {};
            if osr_
                write_mod(name, [fileread([c{2} '.mod']) newline c{5} newline]);
                args = strsplit(strtrim(c{3}));
                args = args(~cellfun(@isempty, args));
            else
                write_mod(name, [fileread([c{2} '.mod']) newline 'estimation(' c{3} ', mh_replic=0, plot_priors=0, nograph);' newline]);
            end
            fx('clear');
            clear lyapunov_symm dyn_first_order_solver   % their persistent variables
            global M_ oo_ options_ estim_params_ bayestopt_ %#ok<REDEFGL>
            CMAES_RUNS = {};
            CMAES_CASE = name;
            [failed, message, warned, state] = run_case(name, args);
            r = struct('failed', failed, 'message', message, 'state', state, 'x', [], 'info', []);
            if ~failed
                if osr_
                    r.x = [cell2mat(struct2cell(oo_.osr.optim_params)); oo_.osr.objective_function];
                    r.info = rmfield(oo_.osr.optimization_info, 'runtime');
                else
                    m = load(fullfile(name, 'Output', [name '_mode.mat']));
                    r.x = [m.xparam1' m.fval];
                    r.info = rmfield(oo_.posterior.optimization.optimization_info, 'runtime');
                end
            end
            if pass == 0, ends{k} = r; continue, end
            if pass == 1, assert(isequaln(r, ends{k}), 'the copy of cmaes.m differs from it: %s', name); end
            fprintf(fi, '%s,failed,%d\n', name, failed);
            if failed, fprintf(fi, '%s,message,%s\n', name, message); end
            fprintf(fi, '%s,lastwarn,%s\n', name, warned);
            write_runs(name, fv, fg, fd);
            if failed, continue, end
            fprintf(fi, '%s,optim_message,%s\n', name, r.info.message);
            if osr_
                write_osr(name, fv);
            else
                fprintf(fi, '%s,parameters,%s\n', name, strjoin(m.parameter_names(:)', ' '));
                o = oo_.posterior.optimization;
                for q = {'iterations', 'funcCount', 'exitflag'}, rowe('info', q{1}, r.info.(q{1}), fv, name); end
                rowe('mode', 'x', o.mode, fv, name);
                rowe('mode', 'log_density', o.log_density, fv, name);
                rowe('mode', 'fval', m.fval, fv, name);
                rowe('mode', 'hh', m.hh, fv, name);
                rowe('mode', 'Variance', o.Variance, fv, name);
                rowe('mode', 'laplace', oo_.MarginalDensity.LaplaceApproximation, fv, name);
            end
        end
    end
    fclose(fv); fclose(fg); fclose(fd); fclose(fi);
end
cmaes_copy(0);
fprintf('make_fixtures: done\n');

function write_osr(name, fv)
    global M_ oo_
    rowe('osr', 'objective_function', oo_.osr.objective_function, fv, name);
    rowe('osr', 'error_indicator', oo_.osr.error_indicator, fv, name);
    for q = {'iterations', 'funcCount', 'exitflag'}, rowe('osr', q{1}, oo_.osr.optimization_info.(q{1}), fv, name); end
    for q = fieldnames(oo_.osr.optim_params)', rowe('optim_param', q{1}, oo_.osr.optim_params.(q{1}), fv, name); end
    for i = 1:M_.param_nbr, rowe('param', M_.param_names{i}, M_.params(i), fv, name); end
    dr = oo_.dr;
    states = M_.endo_names(dr.order_var(M_.nstatic+(1:M_.nspred)));
    for i = 1:M_.endo_nbr
        rowe('dr_ys', M_.endo_names{i}, dr.ys(i), fv, name);
        for j = 1:M_.nspred, rowe('ghx', [M_.endo_names{i} ':' states{j}], dr.ghx(dr.inv_order_var(i), j), fv, name); end
        for j = 1:M_.exo_nbr, rowe('ghu', [M_.endo_names{i} ':' M_.exo_names{j}], dr.ghu(dr.inv_order_var(i), j), fv, name); end
    end
    for i = 1:numel(oo_.var_list)
        rowe('mean', oo_.var_list{i}, oo_.mean(i), fv, name);
        rowe('variance', oo_.var_list{i}, oo_.var(i, i), fv, name);
    end
    if isfield(oo_, 'planner_objective_value')
        rowe('welfare', 'unconditional', oo_.planner_objective_value.unconditional, fv, name);
        rowe('welfare', 'conditional', oo_.planner_objective_value.conditional, fv, name);
    end
end

function write_runs(name, fv, fg, fd)
    global CMAES_RUNS
    for r = 1:numel(CMAES_RUNS)
        R = CMAES_RUNS{r};
        for q = fieldnames(R.start)', rowe(sprintf('run%d', r), q{1}, double(R.start.(q{1})), fv, name); end
        rowe(sprintf('run%d', r), 'draws', size(R.y, 2), fv, name);
        for j = 1:size(R.g, 1), fx('row', fg, sprintf('%s,%d,%d', name, r, j), R.g(j, :)); end
        for j = 1:size(R.y, 2), fx('row', fd, sprintf('%s,%d,%d', name, r, j), R.y(:, j)); end
    end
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

function [failed, message, warned, state] = run_case(name, args)
    failed = false; message = '';
    fprintf('\n##### case %s\n', name);
    lastwarn('');
    t0 = tic;
    try
        evalin('base', sprintf('dynare(%s);', strjoin(cellfun(@(a) ['''' a ''''], [{name} args {'noclearall', 'nolog', 'nograph'}], 'UniformOutput', false), ', ')));
    catch ME
        failed = true;
        message = strtrim(regexprep(ME.message, '[\s,]+', ' '));
        fprintf('##### failed: %s\n', ME.message);
    end
    warned = strtrim(regexprep(lastwarn, '[\s,]+', ' '));
    state = rng;     % the generator at the end
    fprintf('##### %s: %.1f s\n', name, toc(t0));
end

function rowe(object, var, value, fv, name)
    fx('row', fv, sprintf('%s,%s,%s', name, object, var), value);
end
