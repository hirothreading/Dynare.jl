% How far MATLAB's own searches by simulated annealing move under the perturbation of the measured-noise criterion (../measured_noise.jl). Run through
% run_matlab.sh make_noise, on the machine of the fixtures and on the stock Dynare 7.2 files. No value is typed in.
%
% make_fixtures.m runs 5 times: a base run, and 4 runs in which every parameter p (the start of the search included) is replaced by
% p*(1 + 1e-13*s) (1e-13*s for p = 0), s = +-1 (seed 20261222):
%   replays     the start of the search (nudged, in make_fixtures.m);
%   osr         the parameters of the model when osr.run starts, by ../osr/nudge_parameters.m (its header says what a file with several osr
%               commands does);
%   estimation  the vector [xparam1; M_.params] when dynare_estimation_1.m has set the initial values (../cmaes_commands/nudge_estimation.m).
% The base run must reproduce the fixtures bit for bit; a case that doesn't is not measured.
% Output: replay_noise.csv (case,quantity,moves), osr_noise.csv, est_noise.csv (case,object,name,moves): for each value of the fixtures (but
% the rows run<k>) the maximum over the 4 runs of |perturbed - base| (NaN if a run failed or changed what is finite); mode,std: the standard deviations,
% in the place of mode,Variance; case,noise_status,ok or failed.
% est_point_noise.csv (case,run,evaluation,move): the same for the values of the evaluations of est_points.csv, where the 4 runs are still at the
% point of the base run (within 1e-9): the rows whose 10*move exceeds the plain tolerance 1e-9*max(1, |value|).
stock = use_stock_dynare72();
global SEARCH_NUDGE CMAES_NUDGE OSR_NUDGE OSR_NUDGE_LAST OSR_NUDGE_LOG OSR_RUNS
outdir = getenv('OUT_DIR');
here = pwd;
dynare_root = fileparts(which('dynare'));
% a copy of +osr/run.m with three added lines; OSR_RUNS tells nudge_parameters.m which command of a file is the first
mkdir('+osr');
src = fileread(fullfile(dynare_root, '+osr', 'run.m'));
src = before(src, 'np = size(params,1);', 'global OSR_RUNS; M_.params = nudge_parameters(M_.params, M_.param_names); OSR_RUNS{end+1} = 1;');
last = 'oo_.osr = osr_res;';
assert(numel(strfind(src, last)) == 1, 'make_noise: anchor not found in +osr/run.m');
write_file(fullfile('+osr', 'run.m'), strrep(src, last, [last newline 'nudge_parameters(M_.params);']));
% and of dynare_estimation_1.m with one
src = fileread(fullfile(dynare_root, 'estimation', 'dynare_estimation_1.m'));
write_file('dynare_estimation_1.m', before(src, ['%' newline '% perform initial estimation checks;'], '[xparam1, M_] = nudge_estimation(xparam1, M_);'));

sections = strsplit(getenv('SECTIONS'), ',');
if isempty(sections{1}), sections = {'replays', 'osr', 'estimation'}; end
for section = sections
    switch section{1}
        case 'replays', file = 'replays'; noise = 'replay_noise'; nk = 2;
        case 'osr', file = 'osr_fixtures'; noise = 'osr_noise'; nk = 3;
        case 'estimation', file = 'est_fixtures'; noise = 'est_noise'; nk = 3;
    end
    setenv('SECTIONS', section{1});
    OSR_NUDGE_LOG = {};
    R = cell(1, 5); P = cell(1, 5);
    for q = 0:4
        [SEARCH_NUDGE, CMAES_NUDGE, OSR_NUDGE] = deal(q);
        OSR_NUDGE_LAST = [];
        OSR_RUNS = {};
        folder = fullfile(here, sprintf('nudge%d', q));
        if ~isfolder(folder), mkdir(folder); end
        setenv('OUT_DIR', folder);
        if isfile('dynare_minimize_objective.m'), delete('dynare_minimize_objective.m'); end   % make_fixtures.m writes it from Dynare's
        clear functions
        rehash
        assert(startsWith(which('osr.run'), here) && startsWith(which('dynare_estimation_1'), here), 'the copies are not used');
        run_fixtures();
        R{q+1} = read_rows(fullfile(folder, [file '.csv']), nk);
        if strcmp(section{1}, 'estimation'), P{q+1} = read_rows(fullfile(folder, 'est_points.csv'), 3); end
    end
    if strcmp(section{1}, 'estimation'), point_noise(P, outdir, stock); end
    committed = read_rows([file '.csv'], nk);
    fn = fopen(fullfile(outdir, [noise '.csv']), 'w');
    fx('header', fn, ['Moves of MATLAB''s searches (' section{1} ') under parameters times (1 + 1e-13 s), 4 runs, seed 20261222: keys of ' file '.csv,moves.'], 'make_noise.m', stock);
    OSR_NUDGE_LOG = unique(OSR_NUDGE_LOG, 'stable');
    for k = 1:numel(OSR_NUDGE_LOG), fprintf(fn, '# %s\n', OSR_NUDGE_LOG{k}); end
    for c = unique(cellfun(@(k) extractBefore(k, ','), committed.keys_, 'UniformOutput', false), 'stable')
        mine = committed.keys_(startsWith(committed.keys_, [c{1} ',']));
        if nk == 3 && ~any(contains(mine, {',osr,', ',mode,'})), continue, end   % the command stopped
        same = all(cellfun(@(k) isKey(R{1}.values, k) && isequaln(committed.values(k), R{1}.values(k)), mine)) && ...
            sum(startsWith(R{1}.keys_, [c{1} ','])) == numel(mine);
        if same, status = 'ok'; else, status = 'failed: the base does not reproduce the fixtures'; end
        fprintf(fn, '%s,noise_status,%s\n', c{1}, status);
        if ~same, fprintf('NOT MEASURED %s\n', c{1}); continue, end
        for k = mine
            if nk == 3 && startsWith(k{1}, [c{1} ',run']), continue, end
            key = k{1};
            value = @(S) S.values(k{1});
            if endsWith(key, ',mode,Variance')
                key = strrep(key, ',Variance', ',std');
                value = @(S) deviations(S.values(k{1}));
            end
            base = value(R{1});
            move = zeros(size(base));
            for q = 1:4
                if ~isKey(R{q+1}.values, k{1}), move(:) = NaN; continue, end
                v = value(R{q+1});
                if numel(v) ~= numel(base), move(:) = NaN; continue, end
                d = abs(v - base);
                d(v == base | (isnan(v) & isnan(base))) = 0;
                d(isfinite(v) ~= isfinite(base)) = NaN;
                move = max(move, d, 'includenan');
            end
            fprintf(fn, '%s%s\n', key, sprintf(',%.4g', move));
        end
    end
    fclose(fn);
end
fprintf('make_noise: done\n');

function point_noise(P, outdir, stock)
% values of a point: info(1), info(4), the value, the parameters
    fn = fopen(fullfile(outdir, 'est_point_noise.csv'), 'w');
    fx('header', fn, 'Moves of dsge_likelihood.m at points of est_points.csv under parameters times (1 + 1e-13 s), 4 runs, seed 20261222: case,run,evaluation,move.', 'make_noise.m', stock);
    for k = P{1}.keys_
        base = P{1}.values(k{1});
        move = 0;
        for q = 2:5
            if ~isKey(P{q}.values, k{1}), move = NaN; break, end
            v = P{q}.values(k{1});
            if any(abs(v(4:end) - base(4:end)) > 1e-9*max(1, abs(base(4:end)))), move = NaN; break, end
            if v(3) ~= base(3), move = max(move, abs(v(3) - base(3))); end
        end
        if 10*move > 1e-9*max(1, abs(base(3))), fprintf(fn, '%s,%.4g\n', k{1}, move); end
    end
    fclose(fn);
end

function s = deviations(v)
    n = round(sqrt(numel(v)));
    d = diag(reshape(v, n, n))';
    d(d < 0) = NaN;
    s = sqrt(d);
end

function src = before(src, anchor, line)
    assert(numel(strfind(src, anchor)) == 1, 'make_noise: anchor not found once: %s', anchor);
    src = strrep(src, anchor, [line newline anchor]);
end

function write_file(name, text)
    fid = fopen(name, 'w'); fwrite(fid, text); fclose(fid);
end

function run_fixtures()
% make_fixtures.m in a workspace of its own
    make_fixtures;
end

function r = read_rows(file, nk)
% the rows of a file, in order: nk keys, then the values
    r.keys_ = {}; r.values = containers.Map('KeyType', 'char', 'ValueType', 'any');
    for l = splitlines(fileread(file))'
        if isempty(l{1}) || l{1}(1) == '#', continue, end
        f = strsplit(l{1}, ',', 'CollapseDelimiters', false);
        k = strjoin(f(1:nk), ',');
        r.keys_{end+1} = k;
        r.values(k) = str2double(f(nk+1:end));
    end
end
