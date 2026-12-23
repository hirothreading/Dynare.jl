% Fixtures for the parity test of the Hessian at the posterior mode (see README.md). Run it
% through run_matlab.sh. Uses MATLAB Dynare 7.2 routines only; no expected values are typed in.
%
% Cases:
% - fs2000_estimation: fs2000_rho005, MATLAB's estimation command (newrat, default riccati_tol):
%   its mode, the Hessian hessian.m computes there (what dynare_estimation_1.m does with
%   newrat.hess = 1, the default), the posterior variance and the Laplace approximation it reports.
% - fs2000_full_filter: the Hessian at the same point with riccati_tol = -1 (the full Kalman filter
%   in every period, as Dynare.jl), with the variance and Laplace approximation computed from it
%   by the lines of dynare_estimation_1.m.
% - nkm_newrat_end, nkm_julia_newrat_end: NKM with the OccBin piecewise Kalman filter, the Hessian
%   at MATLAB's newrat end point (../occbin_nkm/fixtures_mode.csv) and at Dynare.jl's
%   (../occbin_nkm/points_to_evaluate.csv).

% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m: the .orig-72 copies of the locally patched files of the install,
% PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"); the status text goes into the header of each fixture.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
outdir = getenv('OUT_DIR');

%% fs2000_rho005
dynare('fs2000_rho005', 'noclearall', 'nograph')
[dataset_, dataset_info] = makedataset(options_);
options_ = select_qz_criterium_value(options_);
bounds = estimation_bounds(bayestopt_, estim_params_, M_, options_);
x = oo_.posterior.optimization.mode;
hh = reshape(hessian(@dsge_likelihood, x, options_.gstep, dataset_, dataset_info, options_, M_, estim_params_, bayestopt_, bounds, ...
                     oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state), numel(x), numel(x));
write_case(outdir, 'fs2000_estimation', bayestopt_.name, x, -oo_.posterior.optimization.log_density, hh, ...
           oo_.posterior.optimization.Variance, oo_.MarginalDensity.LaplaceApproximation, stock_status);
options_.riccati_tol = -1;
fval = dsge_likelihood(x, dataset_, dataset_info, options_, M_, estim_params_, bayestopt_, bounds, ...
                       oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
hh = reshape(hessian(@dsge_likelihood, x, options_.gstep, dataset_, dataset_info, options_, M_, estim_params_, bayestopt_, bounds, ...
                     oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state), numel(x), numel(x));
[invhess, laplace] = variance_and_laplace(hh, fval);
write_case(outdir, 'fs2000_full_filter', bayestopt_.name, x, fval, hh, invhess, laplace, stock_status);

%% NKM with the OccBin PKF (mode_compute = 0: the estimation command only evaluates the posterior)
dynare('nkm_pkf', 'noclearall', 'nograph')
[dataset_, dataset_info] = makedataset(options_);
options_ = select_qz_criterium_value(options_);
bounds = estimation_bounds(bayestopt_, estim_params_, M_, options_);
t = readtable('fixtures_mode.csv', 'CommentStyle', '#', 'TextType', 'string');
t = t(t.point == "newrat_end" & t.quantity == "param", :);
assert(isequal(cellstr(t.name), bayestopt_.name), 'parameter order');
points = {'nkm_newrat_end', t.value};
p = readtable('points_to_evaluate.csv', 'TextType', 'string');
p = p(p.point == "julia_newrat_end", :);
points(end+1, :) = {'nkm_julia_newrat_end', cellfun(@(n) p.(n), bayestopt_.name)};
for k = 1:size(points, 1)
    x = points{k, 2};
    fval = dsge_likelihood(x, dataset_, dataset_info, options_, M_, estim_params_, bayestopt_, bounds, ...
                           oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
    hh = reshape(hessian(@dsge_likelihood, x, options_.gstep, dataset_, dataset_info, options_, M_, estim_params_, bayestopt_, bounds, ...
                         oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state), numel(x), numel(x));
    [invhess, laplace] = variance_and_laplace(hh, fval);
    write_case(outdir, points{k, 1}, bayestopt_.name, x, fval, hh, invhess, laplace, stock_status);
end
fprintf('make_fixtures: done\n');

%% local functions
function [invhess, laplace] = variance_and_laplace(hh, likelihood)
% the lines of matlab/estimation/dynare_estimation_1.m (Dynare 7.2) after the mode search
hsd = sqrt(diag(hh));
invhess = inv(hh./(hsd*hsd'))./(hsd*hsd');
stdh = sqrt(diag(invhess));
estim_params_nbr = size(hh, 1);
if ispd(invhess)
    log_det_invhess = log(det(invhess./(stdh*stdh')))+2*sum(log(stdh));
    laplace = .5*estim_params_nbr*log(2*pi) + .5*log_det_invhess - likelihood;
else
    laplace = NaN;
end
end

function write_case(outdir, name, names, x, fval, hh, invhess, laplace, stock_status)
n = numel(x);
fid = fopen(fullfile(outdir, ['fixtures_' name '.csv']), 'w');
fprintf(fid, '# Hessian at the posterior mode (hessian.m), case %s. Written by make_fixtures.m; do not edit.\n', name);
fprintf(fid, '# Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
fprintf(fid, '# Dynare files: %s\n', stock_status);
fprintf(fid, 'quantity,index,name,value\n');
for i = 1:n
    fprintf(fid, 'x,%d,%s,%.17g\n', i, names{i}, x(i));
end
fprintf(fid, 'fval,0,,%.17g\n', fval);
fprintf(fid, 'laplace,0,,%.17g\n', laplace);
fprintf(fid, 'invhess_is_pd,0,,%d\n', ispd(invhess));
for i = 1:n
    for j = 1:n
        fprintf(fid, 'hh,%d,,%.17g\n', (i - 1) * n + j, hh(i, j));
        fprintf(fid, 'invhess,%d,,%.17g\n', (i - 1) * n + j, real(invhess(i, j)));
    end
end
fclose(fid);
end

function bounds = estimation_bounds(bayestopt_, estim_params_, M_, options_)
% the bounds estimation uses (matlab/estimation/dynare_estimation_init.m, Dynare 7.2): the prior's
% support combined with the bounds given in estimated_params
bounds = prior_bounds(bayestopt_, options_.prior_trunc);
[~, ~, ~, lb, ub] = set_prior(estim_params_, M_, options_);
bounds.lb = max(bounds.lb, lb);
bounds.ub = min(bounds.ub, ub);
end
