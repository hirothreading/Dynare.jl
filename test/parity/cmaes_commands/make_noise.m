% How far MATLAB's own searches with opt_algo = 9 and mode_compute = 9 move under the perturbation of the measured-noise criterion
% (../measured_noise.jl). Run through run_matlab.sh make_noise, on the machine of the fixtures and on the stock Dynare 7.2 files.
% No value is typed in.
%
% make_fixtures.m runs 5 times: a base run, and 4 runs in which every parameter p of the model (the start of the search included) is
% replaced by p*(1 + 1e-13*s) (1e-13*s for p = 0), s = +-1:
%   osr         when osr.run starts, by ../osr/nudge_parameters.m (seed 20261222; its header says what a file with several osr commands does);
%   estimation  when dynare_estimation_1.m has set the initial values, the vector [xparam1; M_.params] (nudge_estimation.m, the same seed).
% All 5 get the draws that Julia's cmaes gets in the test, B*z of *_draws.csv (why: ../cmaes/make_noise.m).
%
% osr_noise.csv, est_noise.csv:
%   case,noise_status,ok (or what failed): whether the base run reproduces the results and the generations of the fixtures (not bit for bit:
%                              B'*(B*z) has rounding errors); in osr_noise.csv within 1e-9 max(1, |value|); in est_noise.csv the counts only, and
%   case,base_gap,v            the largest |base - fixture|/max(1, |fixture|) of the mode, its value and the generations
%   case,object,name,moves     for each value of the fixtures (but the rows run<k>) the maximum over the 4 perturbed runs of |perturbed - fixture|:
%                              the base of the move is the fixture, because the base run isn't the fixture bit for bit (../measured_noise.jl, results
%                              that don't repeat); the base run itself is not one of the 4 runs
%   case,run<k>,g<generation>,moves   the same for the values of the generations
%   (NaN: a run doesn't have the value); the rows of a case are kept only if 10*move exceeds the plain tolerance somewhere (Hessian: 1e-6 times
%   sqrt(|H_ii H_jj|); the matrices Variance are left out)
stock = use_stock_dynare72();
global CMAES_NUDGE CMAES_DRAWS OSR_NUDGE OSR_NUDGE_LAST OSR_NUDGE_LOG
outdir = getenv('OUT_DIR');
here = pwd;
sections = strsplit(getenv('SECTIONS'), ',');
if isempty(sections{1}), sections = {'osr', 'estimation'}; end
% a copy of +osr/run.m with added lines; OSR_RUNS tells nudge_parameters.m which command of a file is the first: a new file has no search yet
dynare_root = fileparts(which('dynare'));
mkdir('+osr');
src = fileread(fullfile(dynare_root, '+osr', 'run.m'));
src = before(src, 'np = size(params,1);', 'global OSR_RUNS CMAES_RUNS; OSR_RUNS = CMAES_RUNS; M_.params = nudge_parameters(M_.params, M_.param_names);');
last = 'oo_.osr = osr_res;';
assert(numel(strfind(src, last)) == 1, 'make_noise: anchor not found in +osr/run.m');
write_file(fullfile('+osr', 'run.m'), strrep(src, last, [last newline 'nudge_parameters(M_.params);']));
% and of dynare_estimation_1.m
src = fileread(fullfile(dynare_root, 'estimation', 'dynare_estimation_1.m'));
write_file('dynare_estimation_1.m', before(src, ['%' newline '% perform initial estimation checks;'], '[xparam1, M_] = nudge_estimation(xparam1, M_);'));

for section = sections
    prefix = 'est';
    if strcmp(section{1}, 'osr'), prefix = 'osr'; end
    CMAES_DRAWS = read_draws([prefix '_draws.csv']);
    setenv('SECTIONS', section{1});
    OSR_NUDGE_LOG = {};
    R = cell(1, 5); G = cell(1, 5);
    for q = 0:4
        CMAES_NUDGE = q;
        OSR_NUDGE = q;
        OSR_NUDGE_LAST = [];
        folder = fullfile(here, sprintf('nudge%d', q));
        if ~isfolder(folder), mkdir(folder); end
        setenv('OUT_DIR', folder);
        clear functions
        rehash
        assert(startsWith(which('osr.run'), here) && startsWith(which('dynare_estimation_1'), here), 'the copies are not used');
        run_fixtures();
        R{q+1} = read_rows(fullfile(folder, [prefix '_fixtures.csv']));
        G{q+1} = read_rows(fullfile(folder, [prefix '_generations.csv']));
    end
    R0 = read_rows([prefix '_fixtures.csv']);
    G0 = read_rows([prefix '_generations.csv']);
    fn = fopen(fullfile(outdir, [prefix '_noise.csv']), 'w');
    fx('header', fn, ['Moves of MATLAB''s searches by CMA-ES (' section{1} ') under parameters times (1 + 1e-13 s), 4 runs, seed 20261222: case,object,name,moves.'], 'make_noise.m', stock);
    OSR_NUDGE_LOG = unique(OSR_NUDGE_LOG, 'stable');
    for k = 1:numel(OSR_NUDGE_LOG), fprintf(fn, '# %s\n', OSR_NUDGE_LOG{k}); end
    for c = unique(cellfun(@(k) extractBefore(k, ','), R0.keys_, 'UniformOutput', false), 'stable')
        mine = @(S) S.keys_(startsWith(S.keys_, [c{1} ',']));
        if ~any(contains(mine(R0), {',osr,', ',mode,'})), continue, end   % the command stopped
        gap = max([gap_of(R0, R{1}, setdiff(mine(R0), strcat(c{1}, {',mode,hh', ',mode,Variance'}))), gap_of(G0, G{1}, mine(G0))]);
        same = isequal(mine(R0), mine(R{1})) && isequal(mine(G0), mine(G{1}));
        counts = mine(R0); counts = counts(endsWith(counts, {',iterations', ',funcCount', ',exitflag'}));
        if ~(same && gap_of(R0, R{1}, counts) == 0 && (strcmp(prefix, 'est') || gap <= 1e-9))
            fprintf(fn, '%s,noise_status,failed: the base does not reproduce the fixtures\n', c{1});
            fprintf('NOT MEASURED %s: %g\n', c{1}, gap);
            continue
        end
        fprintf(fn, '%s,noise_status,ok\n', c{1});
        if strcmp(prefix, 'est'), fprintf(fn, '%s,base_gap,%.3g\n', c{1}, gap); end
        keys_ = mine(R0);
        keys_ = keys_(~startsWith(keys_, [c{1} ',run']) & ~endsWith(keys_, ',Variance'));
        rows = [cellfun(@(k) {k, moves(R0, R, k), tolerance(k, R0.values(k))}, keys_, 'UniformOutput', false), ...
                cellfun(@(k) {regexprep(k, ',(\d+),(\d+)$', ',run$1,g$2'), moves(G0, G, k), tolerance(k, G0.values(k))}, mine(G0), 'UniformOutput', false)];
        if max(cellfun(@(r) max(10*r{2}./r{3}), rows)) > 1
            for k = 1:numel(rows), fprintf(fn, '%s%s\n', rows{k}{1}, sprintf(',%.4g', rows{k}{2})); end
        end
    end
    fclose(fn);
end
fprintf('make_noise: done\n');

function src = before(src, anchor, line)
    assert(numel(strfind(src, anchor)) == 1, 'make_noise: anchor not found once: %s', anchor);
    src = strrep(src, anchor, [line newline anchor]);
end

function write_file(name, text)
    fid = fopen(name, 'w'); fwrite(fid, text); fclose(fid);
end

function t = tolerance(k, v)
    t = 1e-9*max(1, abs(v));
    if endsWith(k, ',mode,hh')
        n = round(sqrt(numel(v)));
        d = diag(reshape(v, n, n));
        s = sqrt(abs(d)); s(~isfinite(d)) = 1;
        t = reshape(1e-6*(s*s'), 1, []);
    end
end

function run_fixtures()
% make_fixtures.m in a workspace of its own
    make_fixtures;
end

function g = gap_of(A, B, keys_)
    g = 0;
    for k = keys_
        if ~isKey(B.values, k{1}), g = Inf; return, end
        [a, b] = deal(A.values(k{1}), B.values(k{1}));
        g = max([g, distance(a, b)./max(1, abs(a))]);
    end
end

function d = distance(a, b)
    d = abs(a - b);
    d(a == b | (isnan(a) & isnan(b))) = 0;
    d(isnan(d)) = Inf;
end

function m = moves(F, R, k)
    base = F.values(k);
    m = zeros(size(base));
    for q = 2:5   % the 4 perturbed runs (R{1} is the base run)
        if ~isKey(R{q}.values, k), m(:) = NaN; continue, end
        m = max(m, distance(R{q}.values(k), base), 'includenan');
    end
end

function r = read_rows(file)
% the rows key1,key2,key3,values of a file, in order
    r.keys_ = {}; r.values = containers.Map('KeyType', 'char', 'ValueType', 'any');
    for l = splitlines(fileread(file))'
        if isempty(l{1}) || l{1}(1) == '#', continue, end
        f = strsplit(l{1}, ',', 'CollapseDelimiters', false);
        k = strjoin(f(1:3), ',');
        r.keys_{end+1} = k;
        r.values(k) = str2double(f(4:end));
    end
end

function d = read_draws(file)
    d = containers.Map('KeyType', 'char', 'ValueType', 'any');
    for l = splitlines(fileread(file))'
        if isempty(l{1}) || l{1}(1) == '#', continue, end
        f = strsplit(l{1}, ',');
        k = strjoin(f(1:2), ',');
        if isKey(d, k), v = d(k); else, v = {}; end
        v{end+1} = str2double(f(4:end))'; %#ok<AGROW>
        d(k) = v;
    end
end
