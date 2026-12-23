% Measured noise of MATLAB's PKF objective at the prior draws of pkf_branch_scan.csv (the criterion
% for ill-conditioned test points, ../measured_noise.jl): for every draw with a finite objective,
% the objective is evaluated again 4 times with every parameter p replaced by p*(1 + 1e-13*s)
% (s = +-1, drawn once from a fixed seed; a parameter equal to 0 gets 1e-13*s). The parameters are
% the estimated vector x of the draw (the 9 estimated parameters, shock standard deviations
% included) and every entry of M_.params (those estimated are overwritten by x inside
% dsge_likelihood). move = max over the 4 runs of |objective(perturbed) - objective(base)|.
% The base evaluation goes through the same call as scan_pkf_branches.m and must reproduce the
% committed objective of pkf_branch_scan.csv bit for bit (asserted; the script stops otherwise).
% Writes pkf_branch_scan_noise.csv: draw, objective, move, status (ok; base_inf: MATLAB's objective
% is infinite, not measured; failed: a perturbed run is not finite, move NaN), and the 4 signed
% changes. Uses MATLAB Dynare 7.2 routines only; no value is typed in here.
% Run it through run_matlab.sh make_pkf_noise.

SEED = 20261222;   % fixed in advance (2026-12-22), recorded in the output header
RUNS = 4;
REL = 1e-13;
outfile = fullfile(getenv('OUT_DIR'), 'pkf_branch_scan_noise.csv');
% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m: the .orig-72 copies of the locally
% patched files of the install, PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs").
stock_status = use_stock_dynare72();
dynare('nkm_pkf', 'noclearall', 'nograph')
[dataset_, dataset_info] = makedataset(options_);
options_ = select_qz_criterium_value(options_);
bounds = prior_bounds(bayestopt_, options_.prior_trunc);
call = @(x, M) dsge_likelihood(x, dataset_, dataset_info, options_, M, estim_params_, bayestopt_, bounds, ...
                               oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);

% the draws, as scan_pkf_branches.m wrote them (%.17g: str2double gives the same doubles back)
lines = splitlines(fileread('pkf_branch_scan.csv'));
lines = lines(~startsWith(lines, '#') & strlength(lines) > 0);
head = strsplit(lines{1}, ',');
pcol = zeros(numel(bayestopt_.name), 1);
for i = 1:numel(bayestopt_.name), pcol(i) = find(strcmp(head, bayestopt_.name{i})); end
ocol = find(strcmp(head, 'objective'));

% signs: one column per perturbed run, rows = M_.params then x; from a local stream, so that
% Dynare's own random stream is not touched
stream = RandStream('mt19937ar', 'Seed', SEED);
np = numel(M_.params);
nx = numel(bayestopt_.name);
S = 2 * (rand(stream, np + nx, RUNS) > 0.5) - 1;
perturb = @(v, s) (v ~= 0) .* v .* (1 + REL * s) + (v == 0) .* (REL * s);

fid = fopen(outfile, 'w');
fprintf(fid, '# Measured noise of the PKF objective at the draws of pkf_branch_scan.csv (criterion of ../measured_noise.jl): %d runs, parameters times (1 + %g s), signs from RandStream(''mt19937ar'', ''Seed'', %d), 2 * (rand(%d, %d) > 0.5) - 1, rows M_.params (%s) then x (%s).\n', ...
        RUNS, REL, SEED, np + nx, RUNS, strjoin(cellstr(M_.param_names)', ' '), strjoin(bayestopt_.name', ' '));
for r = 1:RUNS
    fprintf(fid, '# signs of run %d: %s\n', r, strjoin(arrayfun(@(v) sprintf('%d', v), S(:, r)', 'UniformOutput', false), ' '));
end
fprintf(fid, '# Written by make_pkf_noise.m; do not edit. Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
fprintf(fid, '# Dynare files: %s\n', stock_status);
fprintf(fid, 'draw,objective,move,status,delta1,delta2,delta3,delta4\n');
t0 = tic;
for d = 2:numel(lines)
    f = strsplit(lines{d}, ',');
    draw = str2double(f{1});
    x = str2double(f(pcol))';
    committed = str2double(f{ocol});
    if ~isfinite(committed)
        fprintf(fid, '%d,%.17g,NaN,base_inf,NaN,NaN,NaN,NaN\n', draw, committed);
        continue
    end
    base = call(x, M_);
    assert(isequal(base, committed), 'draw %d: the base objective %.17g is not the committed %.17g', draw, base, committed);
    delta = NaN(1, RUNS);
    for r = 1:RUNS
        Mp = M_;
        Mp.params = perturb(M_.params, S(1:np, r));
        delta(r) = call(perturb(x, S(np+1:end, r)), Mp) - base;
    end
    if all(isfinite(delta))
        status = 'ok'; move = max(abs(delta));
    else
        status = 'failed'; move = NaN;
    end
    fprintf(fid, '%d,%.17g,%.17g,%s,%s\n', draw, base, move, status, ...
            strjoin(arrayfun(@(v) sprintf('%.17g', v), delta, 'UniformOutput', false), ','));
end
fprintf(fid, '# seconds %.1f\n', toc(t0));
fclose(fid);
fprintf('make_pkf_noise: done\n');
