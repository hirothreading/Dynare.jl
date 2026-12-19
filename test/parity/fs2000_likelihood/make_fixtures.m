% Writes the fixtures for the fs2000 parity tests (see README.md).
% Run it through run_matlab.sh, which copies the inputs to a temporary folder and sets
% MODEL (the .mod file name without extension) and FIXTURE_OUT. Uses MATLAB Dynare 7.2
% routines only; no values are typed in here.

model = getenv('MODEL');
outfile = getenv('FIXTURE_OUT');
assert(~isempty(model) && ~isempty(outfile), 'MODEL and FIXTURE_OUT must be set');

%% 1. Calibrated values of the estimated parameters: the same model without the estimation
%%    command, so that M_ still holds the calibration
txt = fileread([model '.mod']);
txt2 = regexprep(txt, 'estimation\([^;]*\);', '');
assert(~strcmp(txt, txt2), 'could not remove the estimation command');
fid = fopen([model '_calib.mod'], 'w'); fwrite(fid, txt2); fclose(fid);
dynare([model '_calib'], 'noclearall', 'nograph')
% estim_params_.nvx etc. are only set during estimation, so read the calibration directly,
% in xparam1 order (shock standard deviations, then parameters), as get_all_parameters does.
assert(isempty(estim_params_.var_endo) && isempty(estim_params_.corrx) && isempty(estim_params_.corrn));
ivx = estim_params_.var_exo(:, 1);
x_calib = [sqrt(diag(M_.Sigma_e(ivx, ivx))); M_.params(estim_params_.param_vals(:, 1))];
assert(~any(isnan(x_calib)), 'some estimated parameter is not calibrated');

%% 2. Mode search with the 7.2 defaults (mode_compute=5, newrat). For fs2000.mod the posterior
%%    is unbounded at rho = 0 (beta prior with an asymptote at 0; see README.md), so the end
%%    point is not a mode and is labelled newrat_end. It is labelled mode only if the inverse
%%    Hessian there gives finite, positive variances.
dynare(model, 'noclearall', 'nograph')
x_end = oo_.posterior.optimization.mode;
log_posterior_end = oo_.posterior.optimization.log_density;
end_variance = oo_.posterior.optimization.Variance;
is_mode = ~isempty(end_variance) && all(isfinite(diag(end_variance))) && all(diag(end_variance) > 0);
if is_mode
    end_label = 'mode';
else
    end_label = 'newrat_end';
end

%% 3. Names of the estimated parameters, in xparam1 order
assert(estim_params_.nvn == 0 && estim_params_.ncx == 0 && estim_params_.ncn == 0);
nvx = size(estim_params_.var_exo, 1);
np = size(estim_params_.param_vals, 1);
names = cell(nvx + np, 1);
for i = 1:nvx
    names{i} = ['stderr ' M_.exo_names{estim_params_.var_exo(i, 1)}];
end
for i = 1:np
    names{nvx + i} = M_.param_names{estim_params_.param_vals(i, 1)};
end

%% 4. Check that MATLAB read exactly the doubles in fs2000_data.csv
[ds, ~] = makedataset(options_);
csvdata = readtable('fs2000_data.csv');
assert(ds.nobs == 192, 'expected 192 observations');
for j = 1:numel(ds.name)
    col = csvdata.(ds.name{j});
    assert(isequal(ds.data(:, j), col(1:192)), ['data mismatch for ' ds.name{j}]);
end

%% 5. Evaluate at fixed parameter vectors
options_full = options_;
options_full.riccati_tol = -1;   % never switch to the steady-state filter
points = {'prior_mean', bayestopt_.p1; 'calibration', x_calib; end_label, x_end};

fid = fopen(outfile, 'w');
fprintf(fid, '# %s parity fixtures. Written by make_fixtures.m; do not edit.\n', model);
fprintf(fid, '# Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, ...
        char(datetime('now', 'Format', 'yyyy-MM-dd')));
fprintf(fid, 'point,quantity,name,value\n');
w = @(pt, q, n, v) fprintf(fid, '%s,%s,%s,%.17g\n', pt, q, n, v);

for i = 1:numel(names)
    w('', 'prior_mean', names{i}, bayestopt_.p1(i));
end
for k = 1:size(points, 1)
    pt = points{k, 1};
    x = points{k, 2};
    for i = 1:numel(names)
        w(pt, 'param', names{i}, x(i));
        w(pt, 'logprior', names{i}, priordens(x(i), bayestopt_.pshape(i), bayestopt_.p6(i), ...
                                              bayestopt_.p7(i), bayestopt_.p3(i), bayestopt_.p4(i)));
    end
    w(pt, 'logprior_total', '', evaluate_prior(x, M_, estim_params_, oo_, options_, bayestopt_));
    w(pt, 'loglik_full', '', evaluate_likelihood(x, M_, estim_params_, oo_, options_full, bayestopt_));
    w(pt, 'loglik_default', '', evaluate_likelihood(x, M_, estim_params_, oo_, options_, bayestopt_));
    Mx = set_all_parameters(x, estim_params_, M_);
    [ys, ~, info] = evaluate_steady_state(oo_.steady_state, ...
        [oo_.exo_steady_state; oo_.exo_det_steady_state], Mx, options_, true);
    assert(info(1) == 0, ['steady state failed at ' pt]);
    for i = 1:M_.orig_endo_nbr
        w(pt, 'steady_state', M_.endo_names{i}, ys(i));
    end
end
if is_mode
    mode_std = sqrt(diag(end_variance));
    for i = 1:numel(names)
        w(end_label, 'mode_std', names{i}, mode_std(i));
    end
end
w(end_label, 'log_posterior_kernel', '', log_posterior_end);
fclose(fid);
fprintf('wrote %s\n', outfile);
