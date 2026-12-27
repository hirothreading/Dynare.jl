% How far MATLAB's own osr searches with opt_algo = 8 move under the perturbation of the measured-noise criterion
% (../measured_noise.jl). Run through run_matlab.sh make_noise, on the machine of the fixtures and on the stock Dynare 7.2 files.
% No value is typed in.
%
% The osr section of make_fixtures.m runs 5 times: a base run, and 4 runs in which every parameter p of the model (the start
% of the search included) is replaced by p*(1 + 1e-13*s) (1e-13*s for p = 0), s = +-1, when osr.run starts, by
% ../osr/nudge_parameters.m (seed 20261222; its header says what a file with several osr commands does). The base run must
% reproduce osr_fixtures.csv bit for bit; a case that doesn't is not measured.
% Output: osr_noise.csv, rows case,object,name,moves: for each value of osr_fixtures.csv (but the rows run<k>) the maximum over the 4
% runs of |perturbed - base| (NaN if a run failed or changed what is finite); case,noise_status,ok or failed.
stock = use_stock_dynare72();
global OSR_NUDGE OSR_NUDGE_LAST OSR_NUDGE_LOG OSR_RUNS
outdir = getenv('OUT_DIR');
here = pwd;
% a copy of +osr/run.m with three added lines; OSR_RUNS tells nudge_parameters.m which command of a file is the first
mkdir('+osr');
src = fileread(fullfile(fileparts(which('dynare')), '+osr', 'run.m'));
first = 'np = size(params,1);';
last = 'oo_.osr = osr_res;';
assert(numel(strfind(src, first)) == 1 && numel(strfind(src, last)) == 1, 'make_noise: anchors not found in +osr/run.m');
src = strrep(src, first, ['global OSR_RUNS; M_.params = nudge_parameters(M_.params, M_.param_names); OSR_RUNS{end+1} = 1;' newline first]);
src = strrep(src, last, [last newline 'nudge_parameters(M_.params);']);
fid = fopen(fullfile('+osr', 'run.m'), 'w'); fwrite(fid, src); fclose(fid);
setenv('SECTIONS', 'osr');
OSR_NUDGE_LOG = {};
R = cell(1, 5);
for q = 0:4
    OSR_NUDGE = q;
    OSR_NUDGE_LAST = [];
    OSR_RUNS = {};
    folder = fullfile(here, sprintf('nudge%d', q));
    mkdir(folder);
    setenv('OUT_DIR', folder);
    if isfile('dynare_minimize_objective.m'), delete('dynare_minimize_objective.m'); end   % make_fixtures.m writes it from Dynare's
    clear functions
    rehash
    assert(startsWith(which('osr.run'), here), 'the copy of osr.run is not used');
    run_fixtures();
    R{q+1} = read_rows(fullfile(folder, 'osr_fixtures.csv'));
end
committed = read_rows('osr_fixtures.csv');
fn = fopen(fullfile(outdir, 'osr_noise.csv'), 'w');
fx('header', fn, 'Moves of MATLAB''s osr searches with opt_algo = 8 under parameters times (1 + 1e-13 s), 4 runs, seed 20261222: case,object,name,moves.', 'make_noise.m', stock);
OSR_NUDGE_LOG = unique(OSR_NUDGE_LOG, 'stable');
for k = 1:numel(OSR_NUDGE_LOG), fprintf(fn, '# %s\n', OSR_NUDGE_LOG{k}); end
for c = unique(cellfun(@(k) extractBefore(k, ','), R{1}.keys_, 'UniformOutput', false), 'stable')
    mine = R{1}.keys_(startsWith(R{1}.keys_, [c{1} ',']));
    if ~any(startsWith(mine, [c{1} ',osr,'])), continue, end   % the command stopped
    same = all(cellfun(@(k) isKey(committed.values, k) && isequaln(committed.values(k), R{1}.values(k)), mine)) && ...
        sum(startsWith(committed.keys_, [c{1} ','])) == numel(mine);
    if same, status = 'ok'; else, status = 'failed: the base does not reproduce osr_fixtures.csv'; end
    fprintf(fn, '%s,noise_status,%s\n', c{1}, status);
    if ~same, fprintf('NOT MEASURED %s\n', c{1}); continue, end
    for k = mine(~startsWith(mine, [c{1} ',run']))
        base = R{1}.values(k{1});
        move = zeros(size(base));
        for q = 1:4
            if ~isKey(R{q+1}.values, k{1}), move(:) = NaN; continue, end
            v = R{q+1}.values(k{1});
            d = abs(v - base);
            d(v == base | (isnan(v) & isnan(base))) = 0;
            d(isfinite(v) ~= isfinite(base)) = NaN;
            move = max(move, d, 'includenan');
        end
        fprintf(fn, '%s%s\n', k{1}, sprintf(',%.4g', move));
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
