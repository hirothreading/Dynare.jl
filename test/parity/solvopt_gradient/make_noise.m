% How far MATLAB's own searches by SolvOpt with an analytic gradient move under the perturbation of the measured-noise criterion (../measured_noise.jl). Run
% through run_matlab.sh make_noise, on the machine of the fixtures and on the stock Dynare 7.2 files. No value is typed in.
%
% make_fixtures.m runs 5 times: a base run, and 4 runs in which every parameter p (the start of the search included) is replaced by
% p*(1 + 1e-13*s) (1e-13*s for p = 0), s = +-1 (seed 20261222):
%   replays     the start of the search (nudged, in make_fixtures.m);
%   osr         the parameters of the model when osr.run starts (../osr/nudge_parameters.m);
%   estimation  [xparam1; M_.params] when dynare_estimation_1.m has set the initial values (../cmaes_commands/nudge_estimation.m);
%   mom         [M_.params; xparam0] when +mom/run.m starts (../gmm_smm/nudge_start.m).
% The base run must reproduce the fixtures bit for bit; a case that doesn't is not measured.
% Output: <s>_noise.csv, case,object,name,moves: for each value of the fixtures (but the inputs of a run) the maximum over the 4 runs of
% |perturbed - base| (NaN if a run failed or changed what is finite); mode,std: the standard deviations, in the place of mode,Variance;
% case,noise_status,ok or failed.
% est_trace_noise.csv, case,run,evaluation,moves of the value, the point and the gradient at each evaluation, for the cases of est_cases.txt with the flags m and d whose
% five runs make the same evaluations: the gradients by finite differences (README.md).
stock = use_stock_dynare72();
global SEARCH_NUDGE CMAES_NUDGE OSR_NUDGE MOM_NUDGE OSR_NUDGE_LAST OSR_NUDGE_LOG OSR_RUNS
outdir = getenv('OUT_DIR');
here = pwd;
root = fileparts(which('dynare'));
% copies of the files that start the commands, with added lines
src = fileread(fullfile(root, '+osr', 'run.m'));
src = before(src, 'np = size(params,1);', 'global OSR_RUNS; M_.params = nudge_parameters(M_.params, M_.param_names); OSR_RUNS{end+1} = 1;');
mkdir('+osr');
write_file(fullfile('+osr', 'run.m'), after(src, 'oo_.osr = osr_res;', 'nudge_parameters(M_.params);'));
src = fileread(fullfile(root, 'estimation', 'dynare_estimation_1.m'));
write_file('dynare_estimation_1.m', before(src, ['%' newline '% perform initial estimation checks;'], '[xparam1, M_] = nudge_estimation(xparam1, M_);'));
src = fileread(fullfile(root, '+mom', 'run.m'));
mkdir('+mom');
write_file(fullfile('+mom', 'run.m'), before(src, 'estim_params_ = get_matrix_entries_for_psd_check(M_,estim_params_);', '[M_.params, xparam0] = nudge_start(M_.params, xparam0);'));

files = struct('replays', 'replay', 'osr', 'osr', 'estimation', 'est', 'mom', 'mom');
sections = strsplit(getenv('SECTIONS'), ',');
if isempty(sections{1}), sections = fieldnames(files)'; end
for section = sections
    file = files.(section{1});
    setenv('SECTIONS', section{1});
    OSR_NUDGE_LOG = {};
    R = cell(1, 5);
    T = cell(1, 5);
    for q = 0:4
        [SEARCH_NUDGE, CMAES_NUDGE, OSR_NUDGE, MOM_NUDGE] = deal(q);
        OSR_NUDGE_LAST = [];
        OSR_RUNS = {};
        folder = fullfile(here, sprintf('nudge%d', q));
        if ~isfolder(folder), mkdir(folder); end
        setenv('OUT_DIR', folder);
        if isfile('dynare_minimize_objective.m'), delete('dynare_minimize_objective.m'); end   % make_fixtures.m writes it from Dynare's
        clear functions
        rehash
        assert(startsWith(which('osr.run'), here) && startsWith(which('dynare_estimation_1'), here) && startsWith(which('mom.run'), here), 'the copies are not used');
        run_fixtures();
        R{q+1} = read_rows(fullfile(folder, [file '_fixtures.csv']));
        if strcmp(file, 'est'), T{q+1} = read_rows(fullfile(folder, 'est_traces.csv')); end
    end
    committed = read_rows([file '_fixtures.csv']);
    fn = fopen(fullfile(outdir, [file '_noise.csv']), 'w');
    fx('header', fn, ['Moves of MATLAB''s searches (' section{1} ') under parameters times (1 + 1e-13 s), 4 runs, seed 20261222: case,object,name,moves.'], 'make_noise.m', stock);
    for c = unique(cellfun(@(k) extractBefore(k, ','), committed.keys_, 'UniformOutput', false), 'stable')
        mine = committed.keys_(startsWith(committed.keys_, [c{1} ',']));
        same = all(cellfun(@(k) isKey(R{1}.values, k) && isequaln(committed.values(k), R{1}.values(k)), mine)) && ...
            sum(startsWith(R{1}.keys_, [c{1} ','])) == numel(mine);
        if same, status = 'ok'; else, status = 'failed: the base does not reproduce the fixtures'; end
        fprintf(fn, '%s,noise_status,%s\n', c{1}, status);
        if ~same, fprintf('NOT MEASURED %s\n', c{1}); continue, end
        for k = mine
            key = k{1};
            if contains(key, ',run') && endsWith(key, {',options', ',x0', ',Sw', ',data_moments', ',lb', ',ub'}), continue, end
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
    if strcmp(file, 'est'), write_trace_noise(outdir, T, stock); end
end
fprintf('make_noise: done\n');

function write_trace_noise(outdir, T, stock)
    committed = read_rows('est_traces.csv');
    fn = fopen(fullfile(outdir, 'est_trace_noise.csv'), 'w');
    fx('header', fn, ['Moves of the evaluations of MATLAB''s searches (estimation, flags m and d) under parameters times (1 + 1e-13 s), 4 runs, seed 20261222: ' ...
                      'case,run,evaluation,moves of the value, the parameters, the gradient.'], 'make_noise.m', stock);
    for l = strsplit(strtrim(fileread('est_cases.txt')), newline)
        f = strsplit(l{1}, '|', 'CollapseDelimiters', false);
        if startsWith(l{1}, '#') || ~all(ismember('md', f{3})), continue, end
        mine = @(S) S.keys_(startsWith(S.keys_, [f{1} ',']));
        keys_ = mine(committed);
        if ~all(cellfun(@(S) isequal(mine(S), keys_), T)), fprintf('NOT MEASURED (evaluations) %s\n', f{1}); continue, end
        for k = keys_
            v = cellfun(@(S) S.values(k{1}), T, 'UniformOutput', false);
            assert(isequaln(v{1}, committed.values(k{1})), 'make_noise: the base run does not reproduce the evaluations of %s', f{1});
            assert(all(cellfun(@(w) numel(w) == numel(v{1}) && isequal(w(1:2), v{1}(1:2)), v)));   % the same kind of evaluation, the same error code
            move = zeros(size(v{1}));
            for q = 2:5
                d = abs(v{q} - v{1});
                d(v{q} == v{1} | (isnan(v{q}) & isnan(v{1}))) = 0;
                d(isfinite(v{q}) ~= isfinite(v{1})) = NaN;
                move = max(move, d, 'includenan');
            end
            fprintf(fn, '%s%s\n', k{1}, sprintf(',%.4g', move(4:end)));
        end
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
    assert(isscalar(strfind(src, anchor)), 'make_noise: anchor not found once: %s', anchor);
    src = strrep(src, anchor, [line newline anchor]);
end

function src = after(src, anchor, line)
    assert(isscalar(strfind(src, anchor)), 'make_noise: anchor not found once: %s', anchor);
    src = strrep(src, anchor, [anchor newline line]);
end

function write_file(name, text)
    fid = fopen(name, 'w'); fwrite(fid, text); fclose(fid);
end

function run_fixtures()
% make_fixtures.m in a workspace of its own
    make_fixtures;
end

function r = read_rows(file)
% the rows of a file, in order: case,object,name, then the values
    r.keys_ = {}; r.values = containers.Map('KeyType', 'char', 'ValueType', 'any');
    for l = splitlines(fileread(file))'
        if isempty(l{1}) || l{1}(1) == '#', continue, end
        f = strsplit(l{1}, ',', 'CollapseDelimiters', false);
        k = strjoin(f(1:3), ',');
        r.keys_{end+1} = k;
        r.values(k) = str2double(f(4:end));
    end
end
