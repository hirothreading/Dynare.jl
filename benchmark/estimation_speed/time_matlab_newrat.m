% MATLAB counterpart of time_newrat.jl (see its header): newrat for a fixed number of iterations
% from a fixed start, then hessian.m at the end point, timed with tic/toc; one warm-up run
% excluded, then REPS timed runs. newrat and the objective are called as
% test/parity/newrat/make_fixtures.m calls them (newrat.m directly, as dynare_minimize_objective.m
% does for mode_compute = 5, no mode files written). Run through run_matlab.sh. MATLAB evaluates
% newrat's finite differences serially: the like-for-like Julia row is the 1-task one.
% Untested when written (2026-12-20): check the first run's output.
%
%   model           objective                 start                       iterations
%   nkm_pkf         dsge_likelihood (PKF)     bayestopt_.p1 (prior mean)  5
%   nkm_ivf         occbin.IVF_posterior      bayestopt_.p1               3
%   sw2007_default  dsge_likelihood,          initial values of           3
%                   riccati_tol = -1          estimated_params (set_prior)
outdir = getenv('OUT_DIR');
reps = str2double(getenv('REPS'));
if isnan(reps), reps = 5; end
if strcmp(getenv('ONE_THREAD'), '1'), maxNumCompThreads(1); end
models = {'nkm_pkf', 5; 'nkm_ivf', 3; 'sw2007_default', 3};
fid = fopen(fullfile(outdir, sprintf('matlab_timings_%dthreads.csv', maxNumCompThreads)), 'w');
fprintf(fid, '# Written by benchmark/estimation_speed/time_matlab_newrat.m. Dynare %s, MATLAB %s, %s, maxNumCompThreads %d, %s\n', ...
        dynare_version(), version, computer, maxNumCompThreads, char(datetime('now')));
fprintf(fid, 'model,iterations,fcount,fval,reps,newrat_median_s,newrat_min_s,newrat_max_s,hessian_median_s,hessian_min_s,hessian_max_s,load_before\n');
for m = 1:size(models, 1)
    model = models{m, 1};
    dynare(model, 'noclearall', 'nograph')
    [dataset_, dataset_info] = makedataset(options_);
    options_ = select_qz_criterium_value(options_);
    bounds = estimation_bounds(bayestopt_, estim_params_, M_, options_);
    if strcmp(model, 'sw2007_default')
        options_.riccati_tol = -1;            % the full Kalman filter in every period, as Dynare.jl
        x0 = set_prior(estim_params_, M_, options_);
        objective = @dsge_likelihood;
    elseif strcmp(model, 'nkm_ivf')
        x0 = bayestopt_.p1;
        objective = @occbin.IVF_posterior;
    else
        x0 = bayestopt_.p1;
        objective = @dsge_likelihood;
    end
    options_.newrat.maxiter = models{m, 2};
    args = {dataset_, dataset_info, options_, M_, estim_params_, bayestopt_, bounds, oo_.dr, oo_.steady_state, ...
            oo_.exo_steady_state, oo_.exo_det_steady_state};
    run_search = @() newrat(objective, x0, [bounds.lb bounds.ub], 0, options_.newrat.tolerance.f, options_.newrat.maxiter, ...
                            0, 0, 0, default_hess_info(numel(x0), options_), bayestopt_.p2, options_.gradient_epsilon, ...
                            bayestopt_.name', args{:});
    [x, ~, ~, fval, ~, ~, iterations, fcount] = run_search();   % warm-up
    hessian(objective, x, options_.gstep, args{:});
    [~, load_before] = system('uptime');
    ts = zeros(reps, 1);
    th = zeros(reps, 1);
    for r = 1:reps
        tic; run_search(); ts(r) = toc;
        tic; hessian(objective, x, options_.gstep, args{:}); th(r) = toc;
    end
    fprintf('%s: newrat %d iterations, %d evaluations, median %.3f s; hessian median %.3f s\n', model, iterations, fcount, median(ts), median(th));
    fprintf(fid, '%s,%d,%d,%.17g,%d,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,"%s"\n', model, iterations, fcount, fval, reps, ...
            median(ts), min(ts), max(ts), median(th), min(th), max(th), strtrim(load_before));
end
fclose(fid);

function hess_info = default_hess_info(nx, options_)
% as test/parity/newrat/make_fixtures.m (dynare_minimize_objective.m's defaults for newrat)
hess_info.gstep = options_.gstep;
hess_info.htol = options_.newrat.tolerance.f;   % tolerance.gstep is NaN by default
hess_info.htol_rel = options_.newrat.tolerance.gstep_rel;
hess_info.h1 = options_.gradient_epsilon * ones(nx, 1);
hess_info.robust = options_.newrat.robust;
end

function bounds = estimation_bounds(bayestopt_, estim_params_, M_, options_)
% the bounds estimation uses (matlab/estimation/dynare_estimation_init.m, Dynare 7.2)
bounds = prior_bounds(bayestopt_, options_.prior_trunc);
[~, ~, ~, lb, ub] = set_prior(estim_params_, M_, options_);
bounds.lb = max(bounds.lb, lb);
bounds.ub = min(bounds.ub, ub);
end
