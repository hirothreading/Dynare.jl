% How far MATLAB's own results move under the perturbation of the measured-noise criterion (../measured_noise.jl), for the checks
% of test_mom_analytic.jl at the end of a search and on finite differences. Run it through run_matlab.sh make_noise, on the machine of the fixtures. No value is typed in.
%
% make_fixtures.m runs 5 times: a base run, which must reproduce the committed fixtures bit for bit, and 4 runs in
% which every parameter p of the model (M_.params) and every starting value of an estimated parameter is replaced by p*(1 + 1e-13*s) (1e-13*s for
% p = 0), s = +-1, when +mom/run.m starts (a copy of it in the current folder, with one added line). Signs: RandStream('mt19937ar', 'Seed', 20261222)
% for each case, 2*(rand(n, 4) > 0.5) - 1, a column per run, the parameters of the model first (the seed of ../osr, fixed in advance).
% noise.csv: case,quantity,index,move: the largest |perturbed - base| over the 4 runs (NaN: a run failed or changed what is finite).
stock = use_stock_dynare72();
global MOM_NUDGE
outdir = getenv('OUT_DIR');
here = pwd;
src = fileread(fullfile(fileparts(which('dynare')), '+mom', 'run.m'));
anchor = 'estim_params_ = get_matrix_entries_for_psd_check(M_,estim_params_);';
assert(numel(strfind(src, anchor)) == 1, 'make_noise: anchor not found in +mom/run.m');
if ~isfolder('+mom'), mkdir('+mom'); end
fid = fopen(fullfile('+mom', 'run.m'), 'w');
fwrite(fid, strrep(src, anchor, ['[M_.params, xparam0] = nudge_start(M_.params, xparam0);' newline anchor]));
fclose(fid);
cases = {'ansch_stages', 'ansch_prior', 'sw_gmm', 'nkm_gmm', 'rbc_gmm'};
quantities = {'mode', 'fval', 'std', 'Q', 'model_moments', 'J_test', 'jacobian', 'gradient', 'jacobian_mode2', 'gradient_mode2', 'std_mode2'};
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
    run_fixtures();
    for c = cases, R{q+1}.(c{1}) = read_rows(fullfile(folder, ['fixtures_' c{1} '.csv'])); end
end
fn = fopen(fullfile(outdir, 'noise.csv'), 'w');
fx('header', fn, 'Moves of MATLAB''s estimates and of the quantities there, parameters and start times (1 + 1e-13 s), 4 runs, seed 20261222', 'make_noise.m', stock);
fprintf(fn, 'case,quantity,index,move\n');
for c = cases
    committed = read_rows(fullfile(here, ['fixtures_' c{1} '.csv']));
    base = R{1}.(c{1});
    assert(isequaln(committed, base), 'make_noise: the base run of %s does not reproduce the fixtures', c{1});
    for k = quantities
        if ~isfield(base, k{1}), continue, end
        b = base.(k{1});
        move = zeros(size(b));
        for q = 1:4
            v = R{q+1}.(c{1}).(k{1});
            d = abs(v - b);
            d(isfinite(v) ~= isfinite(b)) = NaN;
            move = max(move, d, 'includenan');
        end
        for i = 1:numel(move), fprintf(fn, '%s,%s,%d,%.4g\n', c{1}, k{1}, i, move(i)); end
    end
end
fclose(fn);
fprintf('make_noise: done\n');

function run_fixtures()
% make_fixtures.m in a workspace of its own
make_fixtures;
end

function r = read_rows(file)
% quantity => values
t = readtable(file, 'CommentStyle', '#', 'TextType', 'char', 'Delimiter', ',');
r = struct();
for q = unique(t.quantity, 'stable')'
    r.(q{1}) = t.value(strcmp(t.quantity, q{1}));
end
end
