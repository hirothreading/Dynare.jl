% End point of MATLAB Dynare 7.2's posterior mode search for the NKM model with the OccBin
% piecewise Kalman filter: default optimizer (mode_compute=5, newrat) from the prior mean (see
% README.md). Writes fixtures_mode.csv. The point is labelled 'mode' only if the inverse Hessian
% there is positive definite, and 'newrat_end' otherwise (then no standard deviations are
% written). Also records MATLAB's own sensitivity at the point, as scan_pkf_branches.m does. Run it
% through run_matlab.sh make_mode_fixtures (about 12 minutes). Uses MATLAB Dynare 7.2 routines
% only; no values are typed in here.

% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m: the .orig-72 copies of the locally patched files of the install,
% PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"); the status text goes into the header of each fixture.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
outfile = fullfile(getenv('OUT_DIR'), 'fixtures_mode.csv');
dynare('nkm_pkf_mode', 'noclearall', 'nograph')
opt = oo_.posterior.optimization;
names = bayestopt_.name;
[~, not_pd] = chol(opt.Variance);
is_mode = all(isfinite(opt.Variance(:))) && not_pd == 0;
if is_mode
    label = 'mode';
else
    label = 'newrat_end';
end
[dataset_, dataset_info] = makedataset(options_);
options_ = select_qz_criterium_value(options_);
bounds = prior_bounds(bayestopt_, options_.prior_trunc);
objective = @(x, opt_) dsge_likelihood(x, dataset_, dataset_info, opt_, M_, estim_params_, bayestopt_, bounds, ...
                                       oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
x = opt.mode;
f = objective(x, options_);
options_db = options_;
options_db.lyapunov_db = true;
xp = x;
xp(1) = xp(1) * (1 + 1e-12);
clear evaluate_likelihood
loglik = evaluate_likelihood(x, M_, estim_params_, oo_, options_, bayestopt_);
fid = fopen(outfile, 'w');
fprintf(fid, '# End point of the NKM posterior mode search with the OccBin PKF, MATLAB newrat from the prior mean. Written by make_mode_fixtures.m; do not edit.\n');
fprintf(fid, '# Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
fprintf(fid, '# Dynare files: %s\n', stock_status);
fprintf(fid, 'point,quantity,name,value\n');
for i = 1:numel(names)
    fprintf(fid, 'start,param,%s,%.17g\n', names{i}, bayestopt_.p1(i));
    fprintf(fid, '%s,param,%s,%.17g\n', label, names{i}, x(i));
    if is_mode
        fprintf(fid, '%s,mode_std,%s,%.17g\n', label, names{i}, sqrt(opt.Variance(i, i)));
    end
end
fprintf(fid, '%s,log_posterior,,%.17g\n', label, opt.log_density);
fprintf(fid, '%s,objective,,%.17g\n', label, f);
fprintf(fid, '%s,loglik,,%.17g\n', label, loglik);
fprintf(fid, '%s,laplace,,%.17g\n', label, oo_.MarginalDensity.LaplaceApproximation);
fprintf(fid, '%s,min_eig_variance,,%.17g\n', label, min(eig((opt.Variance + opt.Variance') / 2)));
fprintf(fid, '%s,sensitivity_doubling,,%.17g\n', label, objective(x, options_db) - f);
fprintf(fid, '%s,sensitivity_parameter,,%.17g\n', label, objective(xp, options_) - f);
fclose(fid);
fprintf('make_mode_fixtures: done (%s)\n', label);
