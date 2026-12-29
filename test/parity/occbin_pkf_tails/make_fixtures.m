% MATLAB Dynare 7.2 reference values of the two OccBin likelihoods (piecewise Kalman filter and inversion filter) at draws
% from the wide priors of the NKM model, and how far MATLAB's own values move (README.md). Run through run_matlab.sh, in a
% temporary folder, on the stock Dynare 7.2 files; no expected value is typed in.
%
% Models: ../occbin_nkm/nkm_pkf.mod and nkm_ivf.mod with observations 36 to 51 (the constraint binds from about the 5th on) instead of 1 to 120.
% Draws: N prior draws from a fixed seed, the same for both filters. At each draw the objective, and with a finite one the
% 4 perturbed runs of the measured-noise criterion (../measured_noise.jl): every parameter p (M_.params and the estimated
% vector) replaced by p*(1 + 1e-13*s), s = +-1 drawn once from a fixed seed; move = the largest change of the objective.
%
% Output (OUT_DIR): fixtures.csv: filter,draw,quantity,name,value, with the quantities param (the draw), objective (minus the log
% posterior), move, delta1 to delta4; regimes.csv: filter,draw,text: the regime sequences of the 16 periods that the piecewise
% Kalman filter found in the base run, 'regime:starts' separated by ';', and in how many of the 4 perturbed runs they are the same.
N = 100;
SEED_DRAWS = 20261229;
SEED_NOISE = 20261222;     % as occbin_nkm/make_pkf_noise.m
REL = 1e-13;
RUNS = 4;
stock = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock);
outdir = getenv('OUT_DIR');
root = fileparts(which('dynare'));
global PKF_REGIMES
% a copy of the filter with one line more, which keeps the regimes
src = fileread(fullfile(root, 'kalman', 'likelihood', 'missing_observations_kalman_filter.m'));
anchor = sprintf('lik(1:s) = .5*lik(1:s);\n');
assert(numel(strfind(src, anchor)) == 1, 'anchor not found');
write_text('missing_observations_kalman_filter.m', strrep(src, anchor, [anchor 'global PKF_REGIMES; if occbin_.status, PKF_REGIMES = regimes_(1:s); end' newline]));
clear functions
rehash
assert(startsWith(which('missing_observations_kalman_filter'), pwd), 'the copy is not used');

fid = fopen(fullfile(outdir, 'fixtures.csv'), 'w');
fx('header', fid, sprintf('OccBin likelihoods of the NKM model, observations 36 to 51, at %d prior draws (seed %d); moves: %d runs, parameters times (1 + %g s), seed %d.', N, SEED_DRAWS, RUNS, REL, SEED_NOISE), 'make_fixtures.m', stock);
fprintf(fid, 'filter,draw,quantity,name,value\n');
fr = fopen(fullfile(outdir, 'regimes.csv'), 'w');
fx('header', fr, 'Regimes found by the piecewise Kalman filter at the draws of fixtures.csv with a finite objective.', 'make_fixtures.m', stock);
fprintf(fr, 'filter,draw,same_in_perturbed_runs,regimes\n');
X = [];
for filter = {'pkf', 'ivf'}
    flt = filter{1};
    text = fileread(['nkm_' flt '.mod']);
    assert(numel(strfind(text, 'nobs=120, first_obs=1')) == 1);
    write_text(['tails_' flt '.mod'], strrep(text, 'nobs=120, first_obs=1', 'nobs=16, first_obs=36'));
    evalin('base', 'clear global M_ options_ oo_ estim_params_ bayestopt_ dataset_ dataset_info estimation_info');
    dynare(['tails_' flt], 'noclearall', 'nograph')
    [dataset_, dataset_info] = makedataset(options_);
    options_ = select_qz_criterium_value(options_);
    bounds = prior_bounds(bayestopt_, options_.prior_trunc);
    if strcmp(flt, 'pkf'), f = @dsge_likelihood; else, f = @occbin.IVF_posterior; end
    call = @(x, M) f(x, dataset_, dataset_info, options_, M, estim_params_, bayestopt_, bounds, oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
    names = bayestopt_.name;
    nx = numel(names);
    if isempty(X)
        rng(SEED_DRAWS, 'twister');
        prior_draw(bayestopt_, options_.prior_trunc);
        X = zeros(nx, N);
        for d = 1:N, X(:, d) = reshape(prior_draw(), [], 1); end
        names_of_X = names;
    end
    assert(isequal(names, names_of_X));
    np = numel(M_.params);
    S = 2 * (rand(RandStream('mt19937ar', 'Seed', SEED_NOISE), np + nx, RUNS) > 0.5) - 1;
    perturb = @(v, s) (v ~= 0) .* v .* (1 + REL * s) + (v == 0) .* (REL * s);
    t0 = tic;
    for d = 1:N
        w = @(q, n, v) fprintf(fid, '%s,%d,%s,%s,%.17g\n', flt, d, q, n, v);
        if strcmp(flt, 'pkf'), for i = 1:nx, w('param', names{i}, X(i, d)); end, end
        PKF_REGIMES = [];
        base = call(X(:, d), M_);
        w('objective', '', base);
        if ~isfinite(base), continue, end
        base_regimes = regime_text(PKF_REGIMES);
        delta = NaN(1, RUNS); same = 0;
        for r = 1:RUNS
            M = M_;
            M.params = perturb(M_.params, S(1:np, r));
            PKF_REGIMES = [];
            delta(r) = call(perturb(X(:, d), S(np+1:end, r)), M) - base;
            same = same + strcmp(regime_text(PKF_REGIMES), base_regimes);
        end
        move = NaN;     % a perturbed run without a finite value: not measured
        if all(isfinite(delta)), move = max(abs(delta)); end
        w('move', '', move);
        for r = 1:RUNS, w(sprintf('delta%d', r), '', delta(r)); end
        if strcmp(flt, 'pkf'), fprintf(fr, '%s,%d,%d,%s\n', flt, d, same, base_regimes); end
    end
    fprintf('=== %s: %d draws, %.0f s\n', flt, N, toc(t0));
end
fclose(fid);
fclose(fr);
fprintf('make_fixtures: done\n');

function t = regime_text(regimes)
t = strjoin(arrayfun(@(q) [sprintf('%d', q.regime) ':' strjoin(arrayfun(@(k) sprintf('%d', k), q.regimestart, 'UniformOutput', false), ' ')], regimes, 'UniformOutput', false), ';');
end
function write_text(name, text)
fid = fopen(name, 'w'); fwrite(fid, text); fclose(fid);
end
