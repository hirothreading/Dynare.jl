% Fixtures for the newrat parity test (see README.md). Run it through run_matlab.sh. Uses MATLAB
% Dynare 7.2 routines only; no expected values are typed in here.
%
% Every objective evaluation made through penalty_objective_function is logged by a copy of that
% file, written into the (temporary) current folder, which MATLAB uses instead of the original:
% the copy differs by one added line.

outdir = getenv('OUT_DIR');
dynare_config();   % puts Dynare's subfolders (optimization, ...) on the path, as dynare does
dynare_root = fileparts(which('dynare'));
global NEWRAT_TRACE
src = fileread(fullfile(dynare_root, 'optimization', 'penalty_objective_function.m'));
anchor = sprintf('if info(1)\n    fval = base_penalty + info(4);\nend');   % the file has no final newline
assert(numel(strfind(src, anchor)) == 1, 'trace anchor not found');
% (info has 2 elements on feasible points: info(4) only exists where a penalty applies)
% (for the closed-form run, the per-period vector arg1 is recorded too, for the replay test)
probe = ['global NEWRAT_TRACE NEWRAT_DLIK NEWRAT_RECORD_DLIK; info4_ = 0; if numel(info) >= 4, info4_ = info(4); end; ' ...
         'NEWRAT_TRACE(end+1, :) = [x(:)'' fval info(1) info4_]; ' ...
         'if isequal(NEWRAT_RECORD_DLIK, true), NEWRAT_DLIK{end+1} = arg1(:)''; end' newline];
fid = fopen('penalty_objective_function.m', 'w');
fwrite(fid, strrep(src, anchor, [anchor newline probe]));
fclose(fid);
clear functions
rehash
assert(startsWith(which('penalty_objective_function'), pwd), 'the copy is not used');

global SUMMARY OUTDIR
SUMMARY = {};
OUTDIR = outdir;
only_toy = strcmp(getenv('NEWRAT_ONLY_TOY'), '1');   % regenerate only the closed-form layer

%% NKM with the OccBin inversion filter (NEWRAT_ONLY_IVF=1 runs only this): the objective is
% occbin.IVF_posterior, which returns no per-period contributions, so newrat's mr_hessian uses no
% outer-product Hessian. newrat.maxiter = 20 (a prefix of the search) keeps the run to minutes.
if strcmp(getenv('NEWRAT_ONLY_IVF'), '1')
    dynare('nkm_ivf', 'noclearall', 'nograph')
    [dataset_, dataset_info] = makedataset(options_);
    options_ = select_qz_criterium_value(options_);
    bounds = estimation_bounds(bayestopt_, estim_params_, M_, options_);
    options_.newrat.maxiter = 20;
    run_newrat('nkm_ivf', @occbin.IVF_posterior, bayestopt_.p1, [bounds.lb bounds.ub], bayestopt_.p2, bayestopt_.name', options_, ...
               dataset_, dataset_info, options_, M_, estim_params_, bayestopt_, bounds, oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
    add('nkm_ivf', 'maxiter', options_.newrat.maxiter);
    write_fixtures('nkm_ivf');
    fprintf('make_fixtures: done (IVF run only)\n');
    return
end

%% 1. closed-form objective
options_ = struct();
options_.gstep = [1e-2; 1.0];
options_.gradient_epsilon = 1e-6;
options_.newrat = struct('tolerance', struct('f', 1e-5, 'gstep_rel', NaN), 'maxiter', 1000, 'robust', false);
x0 = [1; 0.5; 1];
bnd = [-5 * ones(3, 1), 5 * ones(3, 1)];
names = {'x1', 'x2', 'x3'};
% building blocks at x0
[fval0, ~, ~] = penalty_objective_function(x0, @toy_objective, 1e8);
[dum, gg, htol1, igg, hhg, h1] = mr_hessian(x0, @toy_objective, fval0, 0, 1e-5, default_hess_info(3, options_), bnd, NaN(3, 1), 0);
add('toy', 'mr_hessian_hessian', dum(:)); add('toy', 'mr_hessian_gg', gg); add('toy', 'mr_hessian_htol', htol1);
add('toy', 'mr_hessian_igg', igg(:)); add('toy', 'mr_hessian_hhg', hhg(:)); add('toy', 'mr_hessian_h1', h1);
[fc1, xc1, ~, rc1] = csminit1(@toy_objective, x0, fval0, fval0, gg, 0, igg, 0);
add('toy', 'csminit1_fhat', fc1); add('toy', 'csminit1_xhat', xc1); add('toy', 'csminit1_retcode', rc1);
[fg, xg, ig] = mr_gstep(h1, x0, bnd, @toy_objective, fval0, htol1, 0, 0, 1e-6, names, false);
add('toy', 'mr_gstep_f', fg); add('toy', 'mr_gstep_x', xg); add('toy', 'mr_gstep_ig', ig);
global NEWRAT_DLIK NEWRAT_RECORD_DLIK
NEWRAT_DLIK = {};
NEWRAT_RECORD_DLIK = true;
run_newrat('toy', @toy_objective, x0, bnd, NaN(3, 1), names, options_);
NEWRAT_RECORD_DLIK = false;
fid = fopen(fullfile(outdir, 'trace_toy_dlik.csv'), 'w');
fprintf(fid, '# Per-period vector [-log prior; terms] of each evaluation of trace_toy.csv. Written by make_fixtures.m; do not edit.\n');
fprintf(fid, 'eval,%s\n', strjoin(arrayfun(@(k) sprintf('d%d', k), 1:numel(NEWRAT_DLIK{1}), 'UniformOutput', false), ','));
for k = 1:numel(NEWRAT_DLIK)
    fprintf(fid, '%d,%s\n', k, strjoin(arrayfun(@(v) sprintf('%.17g', v), NEWRAT_DLIK{k}, 'UniformOutput', false), ','));
end
fclose(fid);
write_fixtures('toy');
if only_toy
    fprintf('make_fixtures: done (closed-form layer only)\n');
    return
end

%% 2. fs2000_rho005: MATLAB's estimation (default riccati_tol), then riccati_tol = -1
NEWRAT_TRACE = [];
dynare('fs2000_rho005', 'noclearall', 'nograph')
add('fs2000_estimation', 'x', oo_.posterior.optimization.mode);
add('fs2000_estimation', 'fval', -oo_.posterior.optimization.log_density);
add('fs2000_estimation', 'mode_std', sqrt(diag(oo_.posterior.optimization.Variance)));
write_trace('fs2000_estimation', bayestopt_.name');
[dataset_, dataset_info] = makedataset(options_);
options_ = select_qz_criterium_value(options_);
bounds = estimation_bounds(bayestopt_, estim_params_, M_, options_);
options_.riccati_tol = -1;
run_newrat('fs2000_full_filter', @dsge_likelihood, bayestopt_.p1, [bounds.lb bounds.ub], bayestopt_.p2, bayestopt_.name', options_, ...
           dataset_, dataset_info, options_, M_, estim_params_, bayestopt_, bounds, oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);

%% 3. NKM with the OccBin PKF
dynare('nkm_pkf', 'noclearall', 'nograph')
[dataset_, dataset_info] = makedataset(options_);
options_ = select_qz_criterium_value(options_);
bounds = estimation_bounds(bayestopt_, estim_params_, M_, options_);
run_newrat('nkm_pkf', @dsge_likelihood, bayestopt_.p1, [bounds.lb bounds.ub], bayestopt_.p2, bayestopt_.name', options_, ...
           dataset_, dataset_info, options_, M_, estim_params_, bayestopt_, bounds, oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);

write_fixtures('fs2000_estimation');
write_fixtures('fs2000_full_filter');
write_fixtures('nkm_pkf');
fprintf('make_fixtures: done\n');

%% local functions
function add(run, quantity, v)
global SUMMARY
for k = 1:numel(v)
    SUMMARY(end+1, :) = {run, quantity, k, v(k)};
end
end

function write_trace(run, names)
global NEWRAT_TRACE OUTDIR
fid_ = fopen(fullfile(OUTDIR, ['trace_' run '.csv']), 'w');
fprintf(fid_, '# Objective evaluations of newrat (%s), in order. Written by make_fixtures.m; do not edit.\n', run);
fprintf(fid_, '# Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
fprintf(fid_, 'eval,%s,fval,info1,info4\n', strjoin(names, ','));
for k = 1:size(NEWRAT_TRACE, 1)
    fprintf(fid_, '%d,%s\n', k, strjoin(arrayfun(@(v) sprintf('%.17g', v), NEWRAT_TRACE(k, :), 'UniformOutput', false), ','));
end
fclose(fid_);
end

function hess_info = default_hess_info(nx, options_)
hess_info.gstep = options_.gstep;
hess_info.htol = options_.newrat.tolerance.f;   % tolerance.gstep is NaN by default
hess_info.htol_rel = options_.newrat.tolerance.gstep_rel;
hess_info.h1 = options_.gradient_epsilon * ones(nx, 1);
hess_info.robust = options_.newrat.robust;
end

function run_newrat(run, objective, x0, bounds_, prior_std, names, options_, varargin)
global NEWRAT_TRACE
NEWRAT_TRACE = [];
[x, hh, ~, fval, ~, ~, iterations, fcount, exitflag] = newrat(objective, x0, bounds_, 0, options_.newrat.tolerance.f, ...
    options_.newrat.maxiter, 0, 0, 0, default_hess_info(numel(x0), options_), prior_std, options_.gradient_epsilon, names, varargin{:});
add(run, 'x0', x0); add(run, 'x', x); add(run, 'fval', fval); add(run, 'iterations', iterations);
add(run, 'fcount', fcount); add(run, 'exitflag', exitflag); add(run, 'hh', hh(:));
add(run, 'lb', bounds_(:, 1)); add(run, 'ub', bounds_(:, 2));
write_trace(run, names);
end

function write_fixtures(run)
global SUMMARY OUTDIR
fid = fopen(fullfile(OUTDIR, ['fixtures_' run '.csv']), 'w');
fprintf(fid, '# newrat parity fixtures (%s). Written by make_fixtures.m; do not edit.\n', run);
fprintf(fid, '# Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
fprintf(fid, 'run,quantity,index,value\n');
for r = 1:size(SUMMARY, 1)
    if strcmp(SUMMARY{r, 1}, run)
        fprintf(fid, '%s,%s,%d,%.17g\n', SUMMARY{r, :});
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
