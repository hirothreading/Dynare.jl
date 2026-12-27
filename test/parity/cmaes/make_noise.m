% How far MATLAB's own searches move under the perturbation of the measured-noise criterion (../measured_noise.jl), on the machine of
% the fixtures and on the stock Dynare 7.2 files. Run through run_matlab.sh make_noise. No value is typed in.
%
% make_fixtures.m runs 5 times on all the cases: a base run, which must reproduce fixtures.csv and generations.csv bit for bit, and 4
% runs with every element x of the start (osr: every parameter of the model) replaced by x*(1 + 1e-13*s) (1e-13*s for x = 0), s = +-1, from a new RandStream('mt19937ar', 'Seed',
% 20261222) for each case: 2*(rand(n, 4) > 0.5) - 1, a column per run. The perturbed runs get the draws
% that Julia's cmaes gets in test_cmaes.jl, B*z of draws.csv (cmaes_replay.m): with MATLAB's z itself, another basis of a repeated eigenvalue, or
% another sign of an eigenvector, would give another search, which isn't what the test compares.
%
% noise.csv: case,noise_status,ok (or what failed)
%            case,largest_ratio,v             the largest 10*move/(1e-9*max(1,|value|)) of the case: above 1 the case may be listed
%            for the cases that may be listed, the moves (maximum over the 4 runs of |perturbed - base|):
%            case,<x, fval, iterations, funcCount>,moves
%            case,g<generation>,moves         of the values of generations.csv (NaN: a perturbed run has no such generation)
global CMAES_NUDGE CMAES_DRAWS
CMAES_DRAWS = read_draws('draws.csv');
stock = use_stock_dynare72();
outdir = getenv('OUT_DIR');
here = pwd;
names = {};
for l = [splitlines(fileread('cases.txt')); splitlines(fileread('osr_cases.txt'))]'
    if ~isempty(l{1}) && l{1}(1) ~= '#', names{end+1} = extractBefore(l{1}, '|'); end %#ok<SAGROW>
end
F = cell(1, 5); G = cell(1, 5);
for q = 0:4
    CMAES_NUDGE = q;
    folder = fullfile(here, sprintf('nudge%d', q));
    mkdir(folder);
    setenv('OUT_DIR', folder);
    run_fixtures();
    F{q+1} = read_rows(fullfile(folder, 'fixtures.csv'));
    G{q+1} = read_rows(fullfile(folder, 'generations.csv'));
end
F0 = read_rows('fixtures.csv');
G0 = read_rows('generations.csv');
fn = fopen(fullfile(outdir, 'noise.csv'), 'w');
fx('header', fn, 'Moves of MATLAB''s cmaes under a start times (1 + 1e-13 s), 4 runs, seed 20261222: case,quantity,moves.', 'make_noise.m', stock);
for c = names
    mine = @(R) R.keys_(startsWith(R.keys_, [c{1} ',']));
    same = isequal(mine(F0), mine(F{1})) && isequal(mine(G0), mine(G{1})) && ...
        all(cellfun(@(k) isequaln(F0.values(k), F{1}.values(k)), mine(F0))) && all(cellfun(@(k) isequaln(G0.values(k), G{1}.values(k)), mine(G0)));
    if ~same
        fprintf(fn, '%s,noise_status,failed: the base does not reproduce the fixtures\n', c{1});
        continue
    end
    fprintf(fn, '%s,noise_status,ok\n', c{1});
    quantities = cellfun(@(q) [c{1} ',' q], {'x', 'fval', 'iterations', 'funcCount'}, 'UniformOutput', false);
    rows = [cellfun(@(k) {k, moves(F, k)}, quantities, 'UniformOutput', false), ...
            cellfun(@(k) {strrep(k, ',', ',g'), moves(G, k)}, mine(G0), 'UniformOutput', false)];
    values = [cellfun(@(k) F0.values(k), quantities, 'UniformOutput', false), cellfun(@(k) G0.values(k), mine(G0), 'UniformOutput', false)];
    ratio = max(cellfun(@(r, v) max(10*r{2}./(1e-9*max(1, abs(v)))), rows, values));
    fprintf(fn, '%s,largest_ratio,%.3g\n', c{1}, ratio);
    if ratio > 1
        for k = 1:numel(rows), fprintf(fn, '%s%s\n', rows{k}{1}, sprintf(',%.4g', rows{k}{2})); end
    end
end
fclose(fn);
fprintf('make_noise: done\n');

function run_fixtures()
% make_fixtures.m in a workspace of its own
    make_fixtures;
end

function m = moves(R, k)
    base = R{1}.values(k);
    m = zeros(size(base));
    for q = 2:5
        if ~isKey(R{q}.values, k), m(:) = NaN; continue, end
        v = R{q}.values(k);
        d = abs(v - base);
        d(v == base | (isnan(v) & isnan(base))) = 0;
        m = max(m, d, 'includenan');
    end
end

function r = read_rows(file)
    r.keys_ = {}; r.values = containers.Map('KeyType', 'char', 'ValueType', 'any');
    for l = splitlines(fileread(file))'
        if isempty(l{1}) || l{1}(1) == '#', continue, end
        f = strsplit(l{1}, ',', 'CollapseDelimiters', false);
        k = strjoin(f(1:2), ',');
        r.keys_{end+1} = k;
        r.values(k) = str2double(f(3:end));
    end
end

function d = read_draws(file)
    d = struct();
    for l = splitlines(fileread(file))'
        if isempty(l{1}) || l{1}(1) == '#', continue, end
        f = strsplit(l{1}, ',');
        if ~isfield(d, f{1}), d.(f{1}) = {}; end
        d.(f{1}){end+1} = str2double(f(3:end))';
    end
end
