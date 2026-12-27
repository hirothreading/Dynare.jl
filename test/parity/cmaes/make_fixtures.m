% MATLAB Dynare 7.2 reference fixtures for cmaes (README.md). Run through run_matlab.sh, in a temporary folder, on the stock
% Dynare 7.2 files; no expected value is typed in.
%
% Every case of cases.txt is a call of Dynare's own dynare_minimize_objective(..., 9, ...), so that the initial standard deviations, the
% options and the exit flag are Dynare's. It runs twice from the same state of the random numbers: with the installed cmaes.m, then with a copy in the
% temporary folder that has added lines calling cmaes_log.m, which only store values. The two must return the same bits and leave the
% generator in the same state. The state at the end must also be the one that rand(10,1) and then the recorded calls of randn(N,1)
% leave: the draws of draws.csv are all the draws.
% The osr cases (osr_cases.txt) run dynare() on osr_example.mod with opt_algo=9, with the copy.
%
% Output (OUT_DIR), ragged rows without header (%.17g):
%   fixtures.csv      case,quantity,values: H0 (the third argument of cmaes), x, fval, exitflag, iterations, funcCount, countevalNaN, draws (the number
%                     of calls of randn), xmin, fmin, the values of the options that cmaes got; median: MATLAB's median of the numbers before it
%   info.csv          case,kind,value: message (the stop flags), warnings (their number and texts), failed
%   generations.csv   case,generation,counteval,countevalNaN,sigma,best raw value,best value with the penalty of the bounds,best value so far,
%                     xmean (N),diag(C) (N),weights of the bounds (N; 0 without bounds)
%   draws.csv         case,call,B*z (N): the draws z of randn(N,1) times the eigenvectors B of the covariance matrix then in use (see README.md)
stock = use_stock_dynare72();
outdir = getenv('OUT_DIR');
only = getenv('ONLY');
global CMAES_LOG CMAES_NUDGE
if isempty(CMAES_NUDGE), CMAES_NUDGE = 0; end
if isfile('cmaes.m'), delete('cmaes.m'); end
clear functions
rehash
installed = which('cmaes');
assert(contains(installed, fullfile('matlab', 'optimization')), 'cmaes.m is not the installed one');
files = struct();
for f = {'fixtures', 'info', 'generations', 'draws'}
    files.(f{1}) = fopen(fullfile(outdir, [f{1} '.csv']), 'w');
end
fx('header', files.fixtures, 'Results of cmaes called by dynare_minimize_objective: case,quantity,values.', 'make_fixtures.m', stock);
fx('header', files.info, 'Information on the runs of cmaes: case,kind,value.', 'make_fixtures.m', stock);
fx('header', files.generations, 'State of cmaes at the end of each generation: case,generation,counteval,countevalNaN,sigma,raw,sel,bestever,xmean,diagC,weights.', 'make_fixtures.m', stock);
fx('header', files.draws, 'Draws of cmaes in the coordinates of the parameters: case,call,B*z.', 'make_fixtures.m', stock);

cases = read_cases('cases.txt', only);
options0 = default_option_values(struct('dname', 'cmaes', 'fname', 'cmaes', 'bytecode', false, 'block', false));
results = cell(1, numel(cases));
nudged = CMAES_NUDGE > 0;      % a run of make_noise.m: only the copy, on the draws of draws.csv
passes = [false true];
if nudged, passes = true; end
for instrumented = passes
    if instrumented, write_copy(installed, nudged); end
    for k = 1:numel(cases)
        c = cases{k};
        [kind, start, lower, upper, optim, other] = deal(c{2:7});
        x0 = cmaes_nudge(sscanf(start, '%f'));
        bounds = [sscanf(lower, '%f') sscanf(upper, '%f')];
        o = options0;
        if ~isempty(optim), o.optim_opt = strrep(optim, '''''', ''''); end
        if strcmp(other, 'silent'), o.silent_optimizer = true; end
        rng(k, 'twister');
        CMAES_LOG = struct('y', [], 'z', [], 'g', [], 'name', c{1});
        lastwarn('');
        fprintf('\n##### case %s\n', c{1});
        r = struct('failed', 0);
        try
            [text, r.x, r.fval, r.exitflag, ~, ~, ~, r.info] = evalc('dynare_minimize_objective(@cmaes_objective, x0, 9, o, bounds, [], [], [], kind);');
        catch ME
            text = ME.message;
            r.failed = 1; r.message = ME.message;
        end
        disp(text)
        r.rng = rng;
        if ~instrumented
            r.warnings = warnings_of(text);
            results{k} = r;
            continue
        end
        if nudged
            write_run(files, c{1}, r, CMAES_LOG, []);
            continue
        end
        s = results{k};
        assert(isequal(r.failed, s.failed) && isequal(r.rng.State, s.rng.State), 'the copy of cmaes.m differs from it: %s', c{1});
        if ~r.failed
            assert(isequaln(r.x, s.x) && isequaln(r.fval, s.fval) && r.exitflag == s.exitflag && r.info.funcCount == s.info.funcCount && ...
                   r.info.iterations == s.info.iterations && strcmp(r.info.message, s.info.message), 'the copy of cmaes.m differs from it: %s', c{1});
        end
        write_run(files, c{1}, r, CMAES_LOG, k);
        fprintf(files.info, '%s,warnings,%s\n', c{1}, s.warnings);
    end
end

% osr: the state of the generator when cmaes starts is recorded by the copy
oc = {};
if isfile('osr_cases.txt'), oc = read_cases('osr_cases.txt', only); end
for k = 1:numel(oc)
    name = oc{k}{1};
    commands = oc{k}{2};
    if nudged   % all the parameters of the model, the start included, just before the search
        at = strfind(commands, ' osr(');
        assert(isscalar(at), 'no osr command in the case %s', name);
        commands = [commands(1:at) newline 'M_.params = cmaes_nudge(M_.params);' newline commands(at+1:end)];
    end
    fid = fopen([name '.mod'], 'w');
    fwrite(fid, [fileread('osr_example.mod') newline commands newline]);
    fclose(fid);
    fx('clear');
    clear lyapunov_symm dyn_first_order_solver
    global M_ oo_ options_ %#ok<REDEFGL>
    CMAES_LOG = struct('y', [], 'z', [], 'g', [], 'name', name);
    fprintf('\n##### case %s\n', name);
    dynare(name, 'noclearall', 'nolog', 'nograph');
    r = struct('failed', 0, 'x', struct2array(oo_.osr.optim_params)', 'fval', oo_.osr.objective_function, ...
               'exitflag', oo_.osr.optimization_info.exitflag, 'info', oo_.osr.optimization_info, 'rng', []);
    write_run(files, name, r, CMAES_LOG, []);
    fx('row', files.fixtures, [name ',param'], M_.params);
end

% MATLAB's median of an even number of values (../../../src/estimation/cmaes.jl, cmaes_median)
if isempty(only)
    v = rand(RandStream('mt19937ar', 'Seed', 1), 60, 4).*10.^(-3:0);
    for i = 1:size(v, 1), fx('row', files.fixtures, 'median,values', [v(i, :) median(v(i, :))]); end
end
for f = fieldnames(files)', fclose(files.(f{1})); end
fprintf('make_fixtures: done\n');

function write_run(files, name, r, L, seed)
    fprintf(files.info, '%s,failed,%d\n', name, r.failed);
    if r.failed
        fprintf(files.info, '%s,message,%s\n', name, strtrim(regexprep(r.message, '[\s,]+', ' ')));
        return
    end
    n = numel(r.x);
    if ~isempty(seed)
        % the draws account for the state of the generator at the end
        rng(seed, 'twister');
        rand(10, 1);
        for j = 1:size(L.z, 2), assert(isequal(randn(n, 1), L.z(:, j)), 'other draws: %s', name); end
        now_ = rng;
        assert(isequal(now_.State, r.rng.State), 'cmaes made other draws than the recorded ones: %s', name);
    end
    fprintf(files.info, '%s,message,%s\n', name, r.info.message);
    row = @(q, v) fx('row', files.fixtures, [name ',' q], v);
    row('x', r.x); row('fval', r.fval); row('exitflag', r.exitflag);
    row('iterations', r.info.iterations); row('funcCount', r.info.funcCount);
    row('draws', size(L.z, 2));
    for q = fieldnames(L.start)', row(q{1}, L.start.(q{1})); end
    row('x_last', L.last.xmin); row('f_last', L.last.fmin);
    for j = 1:size(L.g, 1), fx('row', files.generations, sprintf('%s,%d', name, j), L.g(j, :)); end
    for j = 1:size(L.y, 2), fx('row', files.draws, sprintf('%s,%d', name, j), L.y(:, j)); end
end

function write_copy(installed, replay)
% cmaes.m with added lines, which only store values (with replay: the draws are those of draws.csv, for make_noise.m)
    src = fileread(installed);
    lines = [newline 'cmaes_log(''draw'', B*arz(:,k), arz(:,k));' newline];
    if replay, lines = [newline 'arz(:,k) = cmaes_replay(arz(:,k), B);' lines]; end
    src = after(src, 'arz(:,k) = randn(N,1); % (re)sample', lines);
    src = after(src, 'out.stopflag = stopflag;', [newline ...
        'if bnd.isactive, log_weights = bnd.weights; else, log_weights = zeros(N,1); end' newline ...
        'cmaes_log(''generation'', [counteval countevalNaN sigma fitness.raw(1) fitness.sel(1) out.solutions.bestever.f xmean'' diagC'' log_weights'']);' newline]);
    src = after(src, 'savetime = myeval(opts.LogTime);', [newline ...
        'global CMAES_LOG; CMAES_LOG.start = struct(''H0'', insigma, ''TolX'', stopTolX, ''TolFun'', stopTolFun, ''MaxIter'', stopMaxIter, ''MaxFunEvals'', stopMaxFunEvals, ' ...
        '''TolUpX'', stopTolUpX, ''TolHistFun'', stopTolHistFun, ''display'', [flgdisplay verbosemodulo], ''saving'', [flgsaving savemodulo savetime]);' newline]);
    src = after(src, 'out.arstopflags{irun} = stopflag;', ' CMAES_LOG.last = struct(''xmin'', xmin, ''fmin'', fmin);');
    fid = fopen('cmaes.m', 'w'); fwrite(fid, src); fclose(fid);
    clear functions
    rehash
    assert(startsWith(which('cmaes'), pwd), 'the copy of cmaes.m is not used');
end

function src = after(src, anchor, lines)
    assert(numel(strfind(src, anchor)) == 1, 'anchor not found once in cmaes.m: %s', anchor);
    src = strrep(src, anchor, [anchor lines]);
end

function w = warnings_of(text)
% the first lines of the warnings in the output
    w = regexp(text, 'Warning: ([^\n\]]*)', 'tokens');
    w = cellfun(@(t) strtrim(regexprep(t{1}, '[\s,]+', ' ')), w, 'UniformOutput', false);
    w = strjoin([{sprintf('%d', numel(w))}, unique(w, 'stable')], ' | ');
end

function cases = read_cases(file, only)
    cases = {};
    for l = splitlines(fileread(file))'
        if isempty(strtrim(l{1})) || startsWith(l{1}, '#'), continue, end
        f = strsplit(l{1}, '|', 'CollapseDelimiters', false);
        if ~isempty(only) && ~ismember(f{1}, strsplit(only, ',')), continue, end
        cases{end+1} = f; %#ok<AGROW>
    end
end
