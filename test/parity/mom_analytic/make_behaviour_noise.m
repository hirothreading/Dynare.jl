% How far MATLAB's own results move in the variations of the small model that test_mom_analytic.jl compares with the measured-noise criterion (../measured_noise.jl): the ends of
% the searches by csminwel, with and without analytic_jacobian. Run it through run_matlab.sh make_behaviour_noise, after make_behaviour, on the machine of the fixtures. No value is
% typed in.
%
% make_behaviour.m runs 5 times on these variations: a base run, which must reproduce the lines of matlab_behaviour.txt exactly, and 4 runs with the perturbation of
% make_noise.m: every parameter of the model and every starting value p of an estimated one replaced by p*(1 + 1e-13*s) (1e-13*s for p = 0), s = +-1, when +mom/run.m starts
% (nudge_start.m; the same seed, 20261222, fixed in advance).
% The variations numerical and analytic_jacobian_no_search (standard errors by finite differences) are measured too, for README.md; the test keeps a plain rule for them.
% noise_behaviour.csv: case,quantity,name,move: the largest |perturbed - base| over the 4 runs (NaN: a run failed or changed what is finite).
stock = use_stock_dynare72();
global MOM_NUDGE
outdir = getenv('OUT_DIR');
here = pwd;
src = fileread(fullfile(fileparts(which('dynare')), '+mom', 'run.m'));
anchor = 'estim_params_ = get_matrix_entries_for_psd_check(M_,estim_params_);';
assert(numel(strfind(src, anchor)) == 1, 'make_behaviour_noise: anchor not found in +mom/run.m');
if ~isfolder('+mom'), mkdir('+mom'); end
fid = fopen(fullfile('+mom', 'run.m'), 'w');
fwrite(fid, strrep(src, anchor, ['[M_.params, xparam0] = nudge_start(M_.params, xparam0);' newline anchor]));
fclose(fid);
cases = {'csminwel', 'csminwel_analytic', 'numerical', 'analytic_jacobian_no_search'};
setenv('ONLY', strjoin(cases, ','));
R = cell(1, 5);
for q = 0:4
    MOM_NUDGE = q;
    folder = fullfile(here, sprintf('nudge%d', q));
    mkdir(folder);
    setenv('OUT_DIR', folder);
    clear functions
    rehash
    assert(startsWith(which('mom.run'), here), 'the copy of mom.run is not used');
    run_behaviour();
    R{q+1} = read_lines(fullfile(folder, 'matlab_behaviour.txt'));
end
committed = read_lines(fullfile(here, 'matlab_behaviour.txt'));
fn = fopen(fullfile(outdir, 'noise_behaviour.csv'), 'w');
fx('header', fn, 'Moves of MATLAB''s results for variations of the small model, parameters and start times (1 + 1e-13 s), 4 runs, seed 20261222', 'make_behaviour_noise.m', stock);
fprintf(fn, 'case,quantity,name,move\n');
for c = cases
    assert(strcmp(committed.(c{1}), R{1}.(c{1})), 'make_behaviour_noise: the base run of %s does not reproduce matlab_behaviour.txt', c{1});
    [labels, base] = numbers(R{1}.(c{1}));
    move = zeros(size(base));
    for q = 1:4
        [l, v] = numbers(R{q+1}.(c{1}));
        assert(isequal(l, labels));
        d = abs(v - base);
        d(isfinite(v) ~= isfinite(base)) = NaN;
        move = max(move, d, 'includenan');
    end
    for i = 1:numel(move), fprintf(fn, '%s,%s,%s,%.4g\n', c{1}, labels{i, :}, move(i)); end
end
fclose(fn);
fprintf('make_behaviour_noise: done\n');

function run_behaviour()
% make_behaviour.m in a workspace of its own
make_behaviour;
end

function r = read_lines(file)
% name => outcome
r = struct();
for l = strsplit(strtrim(fileread(file)), newline)
    if startsWith(l{1}, '#'), continue, end
    k = strfind(l{1}, ' | ');
    r.(l{1}(1:k(1)-1)) = l{1}(k(1)+3:end);
end
end

function [labels, values] = numbers(outcome)
% the numbers of an outcome of make_behaviour.m: rows {quantity, name}, and the values
labels = cell(0, 2);
values = zeros(0, 1);
for what = {'mode', 'std', 'Q', 'J'}
    t = regexp(outcome, ['\<' what{1} ' = ([^;]*)'], 'tokens', 'once');
    s = strsplit(strtrim(t{1}));
    if isscalar(s), s = [{''} s]; end %#ok<AGROW>
    for k = 1:2:numel(s)
        labels(end+1, :) = {what{1}, s{k}}; %#ok<AGROW>
        values(end+1, 1) = str2double(s{k+1}); %#ok<AGROW>
    end
end
end
