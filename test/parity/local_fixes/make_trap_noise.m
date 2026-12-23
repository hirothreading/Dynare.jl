% Measured noise of stock MATLAB Dynare 7.2's PKF objective of nkm_pkf.mod at the points of
% fixtures_trap.csv (the criterion for ill-conditioned test points, ../measured_noise.jl), with the
% stock files (../_common/use_stock_dynare72.m): the objective is evaluated again 4 times with every
% parameter p replaced by p*(1 + 1e-13*s) (s = +-1, drawn once from the fixed seed of
% ../occbin_nkm/make_pkf_noise.m, by the same construction; a parameter equal to 0 gets 1e-13*s).
% The parameters are the estimated vector x of the point (the 9 estimated parameters, shock
% standard deviations included) and every entry of M_.params (those estimated are overwritten by x
% inside dsge_likelihood). move = max over the 4 runs of |objective(perturbed) - objective(base)|.
% The base evaluation must reproduce the committed stock_fval of fixtures_trap.csv bit for bit
% (asserted; the script stops otherwise). Writes trap_noise.csv: point, objective, move, status
% (ok; base_inf: MATLAB's objective is infinite, not measured; failed: a perturbed run is not finite
% or has info(1) ~= 0, move NaN), the 4 signed changes and the 4 info(1) codes. Uses MATLAB Dynare
% 7.2 routines only; no value is typed in here. Run it through run_matlab.sh make_trap_noise.

SEED = 20261222;   % the seed of ../occbin_nkm/make_pkf_noise.m (fixed 2026-12-22)
RUNS = 4;
REL = 1e-13;
status = use_stock_dynare72();
outfile = fullfile(getenv('OUT_DIR'), 'trap_noise.csv');
dynare('nkm_pkf', 'noclearall', 'nograph')
assert(startsWith(which('dsge_likelihood'), pwd), 'the stock dsge_likelihood.m is not used');
[dataset_, dataset_info] = makedataset(options_);
options_ = select_qz_criterium_value(options_);
bounds = prior_bounds(bayestopt_, options_.prior_trunc);
call = @(x, M) dsge_likelihood(x, dataset_, dataset_info, options_, M, estim_params_, bayestopt_, bounds, ...
                               oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);

fixtures = readtable('fixtures_trap.csv', 'CommentStyle', '#', 'TextType', 'string', 'Delimiter', ',');
pnames = unique(fixtures.point, 'stable');

% signs: one column per perturbed run, rows = M_.params then x; from a local stream, so that
% Dynare's own random stream is not touched
stream = RandStream('mt19937ar', 'Seed', SEED);
np = numel(M_.params);
nx = numel(bayestopt_.name);
S = 2 * (rand(stream, np + nx, RUNS) > 0.5) - 1;
perturb = @(v, s) (v ~= 0) .* v .* (1 + REL * s) + (v == 0) .* (REL * s);

fid = fopen(outfile, 'w');
fprintf(fid, '# Measured noise of the PKF objective of nkm_pkf.mod at the points of fixtures_trap.csv (criterion of ../measured_noise.jl), %s: %d runs, parameters times (1 + %g s), signs from RandStream(''mt19937ar'', ''Seed'', %d), 2 * (rand(%d, %d) > 0.5) - 1, rows M_.params (%s) then x (%s).\n', ...
        status, RUNS, REL, SEED, np + nx, RUNS, strjoin(cellstr(M_.param_names)', ' '), strjoin(bayestopt_.name', ' '));
for r = 1:RUNS
    fprintf(fid, '# signs of run %d: %s\n', r, strjoin(arrayfun(@(v) sprintf('%d', v), S(:, r)', 'UniformOutput', false), ' '));
end
fprintf(fid, '# Written by make_trap_noise.m; do not edit. Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
fprintf(fid, 'point,objective,move,status,delta1,delta2,delta3,delta4,info1,info2,info3,info4\n');
t0 = tic;
for p = 1:numel(pnames)
    x = zeros(nx, 1);
    for i = 1:nx
        x(i) = fixtures.value(fixtures.point == pnames(p) & fixtures.quantity == "param" & fixtures.name == bayestopt_.name{i});
    end
    committed = fixtures.value(fixtures.point == pnames(p) & fixtures.quantity == "stock_fval");
    if ~isfinite(committed)
        fprintf(fid, '%s,%.17g,NaN,base_inf,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN\n', pnames(p), committed);
        continue
    end
    base = call(x, M_);
    assert(isequal(base, committed), '%s: the base objective %.17g is not the committed %.17g', pnames(p), base, committed);
    delta = NaN(1, RUNS);
    codes = NaN(1, RUNS);
    for r = 1:RUNS
        Mp = M_;
        Mp.params = perturb(M_.params, S(1:np, r));
        [fval, info] = call(perturb(x, S(np+1:end, r)), Mp);
        delta(r) = fval - base;
        codes(r) = info(1);
    end
    if all(isfinite(delta)) && all(codes == 0)
        st = 'ok'; move = max(abs(delta));
    else
        st = 'failed'; move = NaN;
    end
    fprintf(fid, '%s,%.17g,%.17g,%s,%s,%s\n', pnames(p), base, move, st, ...
            strjoin(arrayfun(@(v) sprintf('%.17g', v), delta, 'UniformOutput', false), ','), ...
            strjoin(arrayfun(@(v) sprintf('%d', v), codes, 'UniformOutput', false), ','));
end
fprintf(fid, '# seconds %.1f\n', toc(t0));
fclose(fid);
fprintf('make_trap_noise: done\n');
