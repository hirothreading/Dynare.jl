% How far MATLAB's own results move under the perturbation of the measured-noise criterion (../measured_noise.jl), for the checks
% of test_mom_analytic23.jl at the end of a search and on finite differences. Run it through run_matlab.sh make_noise, on the machine of the fixtures. No value is typed in.
%
% make_fixtures.m runs 5 times: a base run, which must reproduce the committed fixtures bit for bit at order 2, and 4 runs in
% which every parameter p of the model (M_.params) and every starting value of an estimated parameter is replaced by p*(1 + 1e-13*s) (1e-13*s for
% p = 0), s = +-1, when +mom/run.m starts (a copy of it in the current folder, with one added line). Signs: RandStream('mt19937ar', 'Seed', 20261222)
% for each case, 2*(rand(n, 4) > 0.5) - 1, a column per run, the parameters of the model first (the seed of ../osr, fixed in advance).
% At order 3 MATLAB's own results differ in the last bits from one run to the next (README.md): there the base of the moves is the committed fixture (../measured_noise.jl).
% noise.csv: case,quantity,index,move: the largest |perturbed - base| over the 4 runs (NaN: a run failed or changed what is finite).
% Not sw_growth2, whose search of two iterations is compared with the plain rule.
% One MATLAB process for each run and kind of files, with NUDGE = 0, ..., 4 (run_matlab.sh), then one without NUDGE that compares.
stock = use_stock_dynare72();
global MOM_NUDGE
outdir = getenv('OUT_DIR');
here = pwd;
cases = {'ansch_stages2', 'ansch_prior2', 'nkm_order2', 'rbc_order2', 'ansch_stages3', 'nkm_order3', 'rbc_order3'};
quantities = {'mode', 'fval', 'std', 'Q', 'model_moments', 'J_test', 'jacobian', 'gradient', 'jacobian_mode2', 'gradient_mode2', 'std_mode2'};
if ~isempty(getenv('NUDGE'))
    MOM_NUDGE = str2double(getenv('NUDGE'));
    nudged_run();
    make_fixtures;
    fprintf('make_noise: done\n');
    return
end
R = cell(1, 5);
for q = 0:4
    for c = cases, R{q+1}.(c{1}) = read_rows(fullfile(here, sprintf('nudge%d', q), ['fixtures_' c{1} '.csv'])); end
end
fn = fopen(fullfile(outdir, 'noise.csv'), 'w');
fx('header', fn, 'Moves of MATLAB''s estimates and of the quantities there, parameters and start times (1 + 1e-13 s), 4 runs, seed 20261222', 'make_noise.m', stock);
fprintf(fn, 'case,quantity,index,move\n');
for c = cases
    committed = read_rows(fullfile(here, ['fixtures_' c{1} '.csv']));
    base = R{1}.(c{1});
    if endsWith(c{1}, '3')
        base = committed;
    else
        assert(isequaln(committed, base), 'make_noise: the base run of %s does not reproduce the fixtures', c{1});
    end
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

function r = read_rows(file)
% quantity => values
t = readtable(file, 'CommentStyle', '#', 'TextType', 'char', 'Delimiter', ',');
r = struct();
for q = unique(t.quantity, 'stable')'
    r.(q{1}) = t.value(strcmp(t.quantity, q{1}));
end
end
