% How far MATLAB's own searches move under the perturbation of the measured-noise criterion (../measured_noise.jl), for the
% checks of test_osr.jl at the end of a search and for the replays of csminwel. Run through run_matlab_noise.sh, on the machine of
% the fixtures and on the stock Dynare 7.2 files. No value is typed in.
%
% 1. The searches (noise.csv). make_fixtures.m runs 5 times on all the cases: a base run, and 4
%    runs in which every parameter p of the model (M_.params, the start of the search included) is replaced by p*(1 + 1e-13*s)
%    (1e-13*s for p = 0), s = +-1, when osr.run starts. In a file with several osr commands a value is replaced once: at the
%    first command, and at a later one only if the file has given the parameter another value since. The base run must reproduce
%    fixtures.csv bit for bit; a case that doesn't is not measured. M_.Sigma_e is not perturbed (as in ../dsge_mod_sweep).
%    Rows: case,object,name,moves: for each value of fixtures.csv the maximum over the 4 runs of |perturbed - base| (NaN if a run
%    failed or changed what is finite).
% 2. The replays (noise_replays.csv). The model doesn't enter there: csminwel gets recorded values, and its data are the
%    start and the initial inverse Hessian. csminwel1.m itself is replayed on traces.csv, from x0 and diag(H0), then 4 times with every
%    element v of the two replaced by v*(1 + 1e-13*s). The base replay must ask for the points of traces.csv bit for bit.
%    Rows: case,run,evaluation,moves of the point; evaluation 0: moves of the optimum.
%
% Signs: a new RandStream('mt19937ar', 'Seed', 20261222) for each case (or replay): 2*(rand(n, 4) > 0.5) - 1, a column per run (the
% seed of ../dsge_mod_sweep, fixed in advance); written in comment lines.
stock = use_stock_dynare72();
global OSR_NUDGE OSR_NUDGE_LAST OSR_NUDGE_LOG REPLAY
outdir = getenv('OUT_DIR');
here = pwd;
% a copy of +osr/run.m with two added lines
mkdir('+osr');
src = fileread(fullfile(fileparts(which('dynare')), '+osr', 'run.m'));
first = 'np = size(params,1);';
last = 'oo_.osr = osr_res;';
assert(numel(strfind(src, first)) == 1 && numel(strfind(src, last)) == 1, 'make_noise: anchors not found in +osr/run.m');
src = strrep(src, first, ['M_.params = nudge_parameters(M_.params, M_.param_names);' newline first]);
src = strrep(src, last, [last newline 'nudge_parameters(M_.params);']);
fid = fopen(fullfile('+osr', 'run.m'), 'w'); fwrite(fid, src); fclose(fid);
OSR_NUDGE_LOG = {};
R = cell(1, 5);
for q = 0:4
    OSR_NUDGE = q;
    OSR_NUDGE_LAST = [];
    folder = fullfile(here, sprintf('nudge%d', q));
    mkdir(folder);
    setenv('OUT_DIR', folder);
    % make_fixtures.m writes its copies from Dynare's files
    for f = {'penalty_objective_function.m', 'dynare_minimize_objective.m'}
        if isfile(f{1}), delete(f{1}); end
    end
    clear functions
    rehash
    assert(startsWith(which('osr.run'), here), 'the copy of osr.run is not used');
    run_fixtures();
    R{q+1} = read_rows(fullfile(folder, 'fixtures.csv'));
end
setenv('OUT_DIR', outdir);
committed = read_rows('fixtures.csv');
fn = fopen(fullfile(outdir, 'noise.csv'), 'w');
fx('header', fn, 'Moves of MATLAB''s osr searches under parameters times (1 + 1e-13 s), 4 runs, seed 20261222: case,object,name,moves.', 'make_noise.m', stock);
OSR_NUDGE_LOG = unique(OSR_NUDGE_LOG, 'stable');
for k = 1:numel(OSR_NUDGE_LOG), fprintf(fn, '# %s\n', OSR_NUDGE_LOG{k}); end
% only the cases with a complete base run
keys_ = R{1}.keys_;
cases = unique(cellfun(@(k) extractBefore(k, ','), keys_, 'UniformOutput', false), 'stable');
for c = cases
    mine = keys_(startsWith(keys_, [c{1} ',']));
    if ~any(startsWith(mine, [c{1} ',osr,'])), continue, end
    same = all(cellfun(@(k) isKey(committed.values, k) && isequaln(committed.values(k), R{1}.values(k)), mine)) && ...
        sum(startsWith(committed.keys_, [c{1} ','])) == numel(mine);
    fprintf(fn, '%s,noise_status,%s\n', c{1}, ifelse(same, 'ok', 'failed: the base does not reproduce fixtures.csv'));
    if ~same, fprintf('NOT MEASURED %s\n', c{1}); continue, end
    for k = mine
        base = R{1}.values(k{1});
        move = zeros(size(base));
        for q = 1:4
            if ~isKey(R{q+1}.values, k{1}) || ~isequal(size(R{q+1}.values(k{1})), size(base)), move(:) = NaN; continue, end
            v = R{q+1}.values(k{1});
            d = abs(v - base);
            d(isequaln_elements(v, base)) = 0;
            d(isfinite(v) ~= isfinite(base)) = NaN;
            move = max(move, d, 'includenan');
        end
        fprintf(fn, '%s%s\n', k{1}, sprintf(',%.4g', move));
    end
end
fclose(fn);

% the replays, with Dynare's own files
delete('penalty_objective_function.m');
delete('dynare_minimize_objective.m');
clear functions
rehash
fn = fopen(fullfile(outdir, 'noise_replays.csv'), 'w');
fx('header', fn, 'Moves of the points of csminwel1.m replayed on traces.csv, start and diag(H0) times (1 + 1e-13 s), 4 runs, seed 20261222: case,run,evaluation,moves (0: the optimum).', 'make_noise.m', stock);
T = read_traces('traces.csv');
for c = unique(cellfun(@(k) extractBefore(k, ','), T.keys_, 'UniformOutput', false), 'stable')
    rng(0, 'twister');
    for r = 1:sum(startsWith(T.keys_, [c{1} ',']))
        key = sprintf('%s,%d', c{1}, r);
        trace = T.values(key);
        get_ = @(name) committed.values(sprintf('%s,run%d,%s', c{1}, r, name));
        x0 = get_('x0')'; h0 = get_('H0_diagonal')';
        n = numel(x0);
        S = [zeros(2*n, 1), 2*(rand(RandStream('mt19937ar', 'Seed', 20261222), 2*n, 4) > 0.5) - 1];
        fprintf(fn, '# %s: signs of the start and of diag(H0), one group per run: %s\n', key, strjoin(cellstr(num2str(S(:, 2:5)', '%d ')), ' | '));
        state = rng;
        X = cell(1, 5); P = cell(1, 5);
        for q = 1:5
            rng(state);
            REPLAY = struct('trace', trace, 'k', 0, 'points', NaN(size(trace, 1), n), 'extra', 0);
            nudge = @(v, s) v.*(1 + 1e-13*s) + (v == 0).*(1e-13*s);
            try
                [~, X{q}] = csminwel1(@replayed_objective, nudge(x0, S(1:n, q)), diag(nudge(h0, S(n+1:end, q))), [], get_('crit'), get_('nit'), 2, get_('epsilon'), 0, 0);
            catch ME
                fprintf('%s run %d: %s\n', key, q, ME.message);
                X{q} = NaN(n, 1);
            end
            if REPLAY.k ~= size(trace, 1), X{q} = NaN(n, 1); REPLAY.points(:) = NaN; end   % another search
            P{q} = REPLAY.points;
            if q == 1, after = rng; end
        end
        rng(after);
        same = isequal(P{1}, trace(:, 4:end)) && isequal(X{1}(:), get_('x')');
        fprintf(fn, '%s,noise_status,%s\n', key, ifelse(same, 'ok', 'failed: the base does not reproduce traces.csv'));
        if ~same, fprintf('NOT MEASURED replay %s\n', key); continue, end
        largest = @(A, b) max(cat(3, abs(A{2} - b), abs(A{3} - b), abs(A{4} - b), abs(A{5} - b)), [], 3, 'includenan');
        fprintf(fn, '%s,0%s\n', key, sprintf(',%.4g', largest(X, X{1})));
        m = largest(P, P{1});
        for e = 1:size(m, 1), fprintf(fn, '%s,%d%s\n', key, e, sprintf(',%.4g', m(e, :))); end
    end
end
fclose(fn);
fprintf('make_noise: done\n');

function run_fixtures()
% make_fixtures.m in a workspace of its own
    make_fixtures;
end

function r = read_rows(file)
% the rows case,object,name,values of a file, in order
    r.keys_ = {}; r.values = containers.Map('KeyType', 'char', 'ValueType', 'any');
    for l = splitlines(fileread(file))'
        if isempty(l{1}) || l{1}(1) == '#', continue, end
        f = strsplit(l{1}, ',', 'CollapseDelimiters', false);
        k = strjoin(f(1:3), ',');
        r.keys_{end+1} = k;
        r.values(k) = str2double(f(4:end));
    end
end

function r = read_traces(file)
    r.keys_ = {}; r.values = containers.Map('KeyType', 'char', 'ValueType', 'any');
    for l = splitlines(fileread(file))'
        if isempty(l{1}) || l{1}(1) == '#', continue, end
        f = strsplit(l{1}, ',');
        k = strjoin(f(1:2), ',');
        if ~isKey(r.values, k), r.keys_{end+1} = k; r.values(k) = []; end
        r.values(k) = [r.values(k); str2double(f(4:end))];
    end
end

function e = isequaln_elements(a, b)
    e = a == b | (isnan(a) & isnan(b));
end

function r = ifelse(c, a, b)
    if c, r = a; else, r = b; end
end
