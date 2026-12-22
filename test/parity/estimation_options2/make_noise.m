% Measured noise of MATLAB's mode_check grid values (the criterion for ill-conditioned test points,
% ../measured_noise.jl). For each mode_check run of make_fixtures.m (RUNS below, or ONLY=run1,...),
% the run's copy <run>_x.mod (riccati_tol = -1, as make_fixtures.m writes it) is run, then every grid
% point of every parameter is evaluated again with dsge_likelihood (the objective mode_check.m calls)
% at the point itself (base) and 4 times with every parameter p replaced by p*(1 + 1e-13*s) (s = +-1,
% drawn once from a fixed seed; a parameter equal to 0 gets 1e-13*s). The parameters are the vector
% xx of the grid point (the mode with one entry replaced by the grid value; estimated shock standard
% deviations included) and every entry of M_.params (those estimated are overwritten by xx inside
% dsge_likelihood); the mode of the log-likelihood-kernel column (mode_check.m's dy) is perturbed
% with the same signs. move = max over the 4 runs of |value(perturbed) - value(base)|, for the log
% posterior and for the log likelihood kernel (mode_check.m's two columns).
% The base must reproduce fixtures_values.csv (mode_check.logpost, mode_check.loglik_kernel) bit for
% bit (asserted; the script stops otherwise).
%
% Output (OUT_DIR): fixtures_mode_check_noise.csv, ragged rows without header as fixtures_values.csv:
%   run,mode_check.logpost.move,<i>,v1,...         per grid point of parameter i (NaN where not measured)
%   run,mode_check.loglik_kernel.move,<i>,v1,...
%   run,mode_check.noise_status,<i>,c1,...         0 measured; 1 MATLAB's base value is NaN (the model
%                                                  is not solved there), not measured; 2 a perturbed
%                                                  run is not finite, move NaN
%   run,mode_check.nan_flips,<i>,c1,...            number of the 4 perturbed runs whose log posterior is NaN
%                                                  while the base's is not, or is not NaN while the base's
%                                                  is (where the base is NaN, the 4 perturbed runs are
%                                                  evaluated for this count only; the other rows are as above)
%   run,mode_check.nan_flip_min,<i>,v1,...         where the base log posterior is NaN (status 1): the smallest
%   run,mode_check.nan_flip_max,<i>,v1,...         and the largest of the perturbed runs' log posteriors that
%                                                  are not NaN (NaN if all 4 are NaN); NaN at every other point
%   run,mode_check.nan_flip_kernel_min,<i>,v1,...  the same for the log likelihood kernel (over the perturbed
%   run,mode_check.nan_flip_kernel_max,<i>,v1,...  runs whose log posterior is not NaN)
% Uses MATLAB Dynare 7.2 routines only; no value is typed in here. Run it through
% run_matlab.sh make_noise (about 2 minutes).
addpath(pwd);
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR is not set');
global M_ oo_ options_ estim_params_ bayestopt_
SEED = 20261222;   % fixed in advance (2026-12-22), recorded in the output header
NRUNS = 4;
REL = 1e-13;
RUNS = {'fs_mc', 'fs_mc_opts', 'fs_mc_inf', 'fs_mc_loglin', 'sw_mc'};
if ~isempty(getenv('ONLY')), RUNS = RUNS(ismember(RUNS, strsplit(getenv('ONLY'), ','))); end
% inputs written by make_fixtures.m (committed in this folder)
copyfile(fullfile(outdir, 'fs2000_gross_data.csv'), '.');
copyfile(fullfile(outdir, 'fs2000_log_data.csv'), '.');
committed = read_values(fullfile(outdir, 'fixtures_values.csv'));
perturb = @(v, s) (v ~= 0) .* v .* (1 + REL * s) + (v == 0) .* (REL * s);

fv = fopen(fullfile(outdir, 'fixtures_mode_check_noise.csv'), 'w');
fprintf(fv, '# Measured noise of the mode_check grid values (criterion of ../measured_noise.jl): ragged rows without header: run,object,name,values. %d runs, parameters times (1 + %g s), signs for each run of this file from a new RandStream(''mt19937ar'', ''Seed'', %d): 2 * (rand(n, %d) > 0.5) - 1, rows M_.params then the estimated vector (bayestopt_.name order); the signs are printed below.\n', ...
        NRUNS, REL, SEED, NRUNS);
fprintf(fv, '# Rows: mode_check.logpost.move and mode_check.loglik_kernel.move (NaN where not measured); mode_check.noise_status (0 measured, 1 base NaN, 2 a perturbed run not finite); mode_check.nan_flips: number of the %d perturbed runs whose log posterior is NaN where the base''s is not, or not NaN where the base''s is NaN; mode_check.nan_flip_min, nan_flip_max (log posterior) and nan_flip_kernel_min, nan_flip_kernel_max (log likelihood kernel): where the base is NaN, the smallest and largest value over the perturbed runs whose log posterior is not NaN (NaN if none, and at every other point).\n', NRUNS);
fprintf(fv, '# Written by make_noise.m; do not edit. Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
t_total = tic;
for r = 1:numel(RUNS)
    name = RUNS{r};
    src = fileread([name '.mod']);
    k = strfind(src, 'estimation(');
    assert(numel(k) == 1, 'one estimation command expected');
    fid = fopen([name '_x.mod'], 'w');
    fprintf(fid, '%s', [src(1:k-1) sprintf('verbatim;\noptions_.riccati_tol = -1;\nend;\n') src(k:end)]);
    fclose(fid);
    fx('clear');
    global M_ oo_ options_ estim_params_ bayestopt_ %#ok<REDEFGL>
    dynare([name '_x'], 'noclearall', 'nograph');
    % the objective as dynare_estimation_1.m passes it to mode_check.m
    opts = options_;
    opts.analytic_derivation = false;
    [dataset_, dataset_info] = makedataset(opts);
    opts = select_qz_criterium_value(opts);
    [~, ~, ~, lb, ub] = set_prior(estim_params_, M_, opts);
    bounds = prior_bounds(bayestopt_, opts.prior_trunc);
    bounds.lb = max(bounds.lb, lb);
    bounds.ub = min(bounds.ub, ub);
    objective = @(x, M) dsge_likelihood(x, dataset_, dataset_info, opts, M, estim_params_, bayestopt_, bounds, ...
                                        oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
    lnprior = @(x) priordens(x, bayestopt_.pshape, bayestopt_.p6, bayestopt_.p7, bayestopt_.p3, bayestopt_.p4);
    np = numel(M_.params);
    nx = numel(bayestopt_.name);
    % a new stream for each run (local: Dynare's own stream is not touched), so that the signs don't depend on ONLY
    stream = RandStream('mt19937ar', 'Seed', SEED);
    S = 2 * (rand(stream, np + nx, NRUNS) > 0.5) - 1;
    fprintf(fv, '# %s: M_.params %s; estimated %s\n', name, strjoin(cellstr(M_.param_names)', ' '), strjoin(bayestopt_.name', ' '));
    for q = 1:NRUNS
        fprintf(fv, '# %s: signs of run %d: %s\n', name, q, strjoin(arrayfun(@(v) sprintf('%d', v), S(:, q)', 'UniformOutput', false), ' '));
    end
    % the mode (mode_check.m's xparam1): mode_check.mode of the fixture, in bayestopt_ order
    mode = zeros(nx, 1);
    for i = 1:nx, mode(i) = committed(sprintf('%s|mode_check.mode|%d', name, i)); end
    Mps = cell(NRUNS, 1);
    for q = 1:NRUNS
        Mps{q} = M_;
        Mps{q}.params = perturb(M_.params, S(1:np, q));
    end
    for i = 1:nx
        grid = committed(sprintf('%s|mode_check.grid|%d', name, i));
        lp_fix = committed(sprintf('%s|mode_check.logpost|%d', name, i));
        lk_fix = committed(sprintf('%s|mode_check.loglik_kernel|%d', name, i));
        n = numel(grid);
        mv_lp = NaN(n, 1); mv_lk = NaN(n, 1); status = zeros(n, 1); flips = zeros(n, 1);
        fl_lp = NaN(n, 2); fl_lk = NaN(n, 2);   % [min max] over the perturbed runs at base-NaN points
        for j = 1:n
            xx = mode;
            xx(i) = grid(j);
            [lp, lk] = point(objective, lnprior, xx, mode, M_);
            assert(isequaln(lp, lp_fix(j)) && isequaln(lk, lk_fix(j)), ...
                   '%s parameter %d point %d: base %.17g / %.17g, committed %.17g / %.17g', name, i, j, lp, lk, lp_fix(j), lk_fix(j));
            if isnan(lp)
                status(j) = 1;
                % nan_flips only: how many of the perturbed runs give a log posterior that is not NaN,
                % and the range of their values
                v_lp = NaN(NRUNS, 1); v_lk = NaN(NRUNS, 1);
                for q = 1:NRUNS
                    sx = S(np+1:end, q);
                    [v_lp(q), v_lk(q)] = point(objective, lnprior, perturb(xx, sx), perturb(mode, sx), Mps{q});
                    flips(j) = flips(j) + ~isnan(v_lp(q));
                end
                ok = ~isnan(v_lp);
                if any(ok)
                    fl_lp(j, :) = [min(v_lp(ok)) max(v_lp(ok))];
                    fl_lk(j, :) = [min(v_lk(ok)) max(v_lk(ok))];
                end
                continue
            end
            d_lp = NaN(NRUNS, 1); d_lk = NaN(NRUNS, 1);
            for q = 1:NRUNS
                sx = S(np+1:end, q);
                [lpp, lkp] = point(objective, lnprior, perturb(xx, sx), perturb(mode, sx), Mps{q});
                flips(j) = flips(j) + isnan(lpp);
                d_lp(q) = lpp - lp;
                d_lk(q) = lkp - lk;
            end
            if all(isfinite(d_lp)) && all(isfinite(d_lk))
                mv_lp(j) = max(abs(d_lp));
                mv_lk(j) = max(abs(d_lk));
            else
                status(j) = 2;
            end
        end
        fx('row', fv, sprintf('%s,mode_check.logpost.move,%d', name, i), mv_lp);
        fx('row', fv, sprintf('%s,mode_check.loglik_kernel.move,%d', name, i), mv_lk);
        fx('row', fv, sprintf('%s,mode_check.noise_status,%d', name, i), status);
        fx('row', fv, sprintf('%s,mode_check.nan_flips,%d', name, i), flips);
        fx('row', fv, sprintf('%s,mode_check.nan_flip_min,%d', name, i), fl_lp(:, 1));
        fx('row', fv, sprintf('%s,mode_check.nan_flip_max,%d', name, i), fl_lp(:, 2));
        fx('row', fv, sprintf('%s,mode_check.nan_flip_kernel_min,%d', name, i), fl_lk(:, 1));
        fx('row', fv, sprintf('%s,mode_check.nan_flip_kernel_max,%d', name, i), fl_lk(:, 2));
    end
    fprintf('make_noise: %s done\n', name);
end
fprintf(fv, '# seconds %.1f\n', toc(t_total));
fclose(fv);
fprintf('make_noise: done\n');

% mode_check.m's two columns at xx: log posterior -fval (NaN where the objective fails) and the log
% likelihood kernel -(fval + lnprior(xx) - lnprior(mode))
function [lp, lk] = point(objective, lnprior, xx, mode, M)
[fval, ~, exit_flag] = objective(xx, M);
if ~exit_flag
    fval = NaN;
end
lp = -fval;
lk = -(fval + lnprior(xx) - lnprior(mode));
end

% fixtures_values.csv: 'run|object|name' => values
function m = read_values(file)
m = containers.Map();
lines = splitlines(fileread(file));
for k = 1:numel(lines)
    l = lines{k};
    if isempty(l) || l(1) == '#', continue, end
    f = strsplit(l, ',');
    m(strjoin(f(1:3), '|')) = str2double(f(4:end))';
end
end
