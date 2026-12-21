% Fixtures for the newrat parity test on Smets and Wouters (2007) (see README.md). Run it through
% run_matlab.sh. Uses MATLAB Dynare 7.2 routines only; no expected values are typed in here.
%
% Set-up: ../sw2007/sw2007_default.mod (the default estimation set-up: lik_init = 1, no presample),
% the full Kalman filter in every period (riccati_tol = -1, as Dynare.jl), newrat called as
% dynare_minimize_objective.m calls it for mode_compute = 5, from the initial values of
% estimated_params (set_prior's xparam1), with the bounds estimation uses.
%
% Every objective evaluation made through penalty_objective_function is logged by a copy of that
% file, written into the (temporary) current folder, which MATLAB uses instead of the original:
% the copy differs by one added line. Runs:
%   A. the full search: its points, thinned before writing (every THIN-th evaluation, and every
%      evaluation with a non-zero error code), and its end point;
%   B. the first REPLAY_ITERATIONS iterations (newrat.maxiter): every evaluation, and the vector
%      [-log prior; per-period contributions] (dsge_likelihood's DLIK) of the evaluations made
%      inside mr_hessian, the only ones whose vector newrat uses (outer-product Hessian); the
%      vectors go to a binary file (float64, little endian) to keep the fixtures small;
%   C. newrat restarted at A's end point;
%   and hessian.m (options_.gstep), the posterior variance and the Laplace approximation at A's end
%   point, as dynare_estimation_1.m computes them.

outdir = getenv('OUT_DIR');
THIN = 40;
REPLAY_ITERATIONS = 2;
dynare_config();
dynare_root = fileparts(which('dynare'));
global NEWRAT_TRACE NEWRAT_DLIK NEWRAT_RECORD_DLIK
src = fileread(fullfile(dynare_root, 'optimization', 'penalty_objective_function.m'));
anchor = sprintf('if info(1)\n    fval = base_penalty + info(4);\nend');   % the file has no final newline
assert(numel(strfind(src, anchor)) == 1, 'trace anchor not found');
probe = ['global NEWRAT_TRACE NEWRAT_DLIK NEWRAT_RECORD_DLIK; info4_ = 0; if numel(info) >= 4, info4_ = info(4); end; ' ...
         'NEWRAT_TRACE(end+1, :) = [x(:)'' fval info(1) info4_]; ' ...
         'if isequal(NEWRAT_RECORD_DLIK, true), st_ = dbstack; ' ...
         'if any(strcmp({st_.name}, ''mr_hessian'')), NEWRAT_DLIK{end+1} = [size(NEWRAT_TRACE, 1); arg1(:)]; end; end' newline];
fid = fopen('penalty_objective_function.m', 'w');
fwrite(fid, strrep(src, anchor, [anchor newline probe]));
fclose(fid);
clear functions
rehash
assert(startsWith(which('penalty_objective_function'), pwd), 'the copy is not used');

dynare('sw2007_default', 'noclearall', 'nograph')
[dataset_, dataset_info] = makedataset(options_);
options_ = select_qz_criterium_value(options_);
bounds = estimation_bounds(bayestopt_, estim_params_, M_, options_);
options_.riccati_tol = -1;
x0 = set_prior(estim_params_, M_, options_);
args = {dataset_, dataset_info, options_, M_, estim_params_, bayestopt_, bounds, oo_.dr, oo_.steady_state, ...
        oo_.exo_steady_state, oo_.exo_det_steady_state};
names = bayestopt_.name';
header = sprintf('# Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
summary = {};

%% A. the full search
NEWRAT_TRACE = [];
NEWRAT_RECORD_DLIK = false;
tic;
[xa, ~, ~, fa, ~, ~, ita, fca, efa] = run_newrat(x0, bounds, options_, options_.newrat.maxiter, bayestopt_, args);
ta = toc;
T = NEWRAT_TRACE;
na = size(T, 1);
keep = false(size(T, 1), 1);
keep(1:THIN:end) = true;
keep(end) = true;
keep(T(:, end-1) ~= 0) = true;
write_trace(outdir, 'trace_full_thinned', names, find(keep), T(keep, :), header, ...
            sprintf('every %d-th evaluation of the full search (%d evaluations), the last one, and every one with a non-zero error code', THIN, size(T, 1)));
summary = [summary; add('full', 'x0', x0); add('full', 'x', xa); add('full', 'fval', fa); add('full', 'iterations', ita); ...
           add('full', 'fcount', fca); add('full', 'exitflag', efa); add('full', 'lb', bounds.lb); add('full', 'ub', bounds.ub); ...
           add('full', 'evaluations', size(T, 1)); add('full', 'nonzero_error_codes', nnz(T(:, end-1))); add('full', 'seconds', ta)];

%% B. the first iterations, with the per-period vectors of mr_hessian's evaluations
NEWRAT_TRACE = [];
NEWRAT_DLIK = {};
NEWRAT_RECORD_DLIK = true;
[xb, ~, ~, fb, ~, ~, itb, fcb, efb] = run_newrat(x0, bounds, options_, REPLAY_ITERATIONS, bayestopt_, args);
NEWRAT_RECORD_DLIK = false;
T = NEWRAT_TRACE;
write_trace(outdir, 'trace_replay', names, (1:size(T, 1))', T, header, ...
            sprintf('every evaluation of newrat with maxiter = %d', REPLAY_ITERATIONS));
% one column per evaluation inside mr_hessian: [evaluation; DLIK], NaN where DLIK is empty
% (an infeasible point: mr_hessian then treats the vector as missing, as it does with NaN)
L = max(cellfun(@numel, NEWRAT_DLIK));
D = NaN(L, numel(NEWRAT_DLIK));
for k = 1:numel(NEWRAT_DLIK)
    D(1:numel(NEWRAT_DLIK{k}), k) = NEWRAT_DLIK{k};
end
fid = fopen(fullfile(outdir, 'replay_dlik.f64'), 'w', 'ieee-le');
fwrite(fid, D, 'float64');
fclose(fid);
summary = [summary; add('replay', 'maxiter', REPLAY_ITERATIONS); add('replay', 'x', xb); add('replay', 'fval', fb); ...
           add('replay', 'iterations', itb); add('replay', 'fcount', fcb); add('replay', 'exitflag', efb); ...
           add('replay', 'dlik_rows', size(D, 1)); add('replay', 'dlik_columns', size(D, 2))];

%% C. restart at A's end point
NEWRAT_TRACE = [];
[xc, ~, ~, fc, ~, ~, itc, fcc, efc] = run_newrat(xa, bounds, options_, options_.newrat.maxiter, bayestopt_, args);
summary = [summary; add('restart', 'x', xc); add('restart', 'fval', fc); add('restart', 'iterations', itc); ...
           add('restart', 'fcount', fcc); add('restart', 'exitflag', efc); add('restart', 'fval_start', NEWRAT_TRACE(1, end-2))];

%% the Hessian (hessian.m), the posterior variance and the Laplace approximation at A's end point
fval = dsge_likelihood(xa, args{:});
hh = reshape(hessian(@dsge_likelihood, xa, options_.gstep, args{:}), numel(xa), numel(xa));
[invhess, laplace] = variance_and_laplace(hh, fval);
summary = [summary; add('hessian', 'fval', fval); add('hessian', 'laplace', laplace); add('hessian', 'invhess_is_pd', ispd(invhess)); ...
           add('hessian', 'hh', reshape(hh', [], 1)); add('hessian', 'invhess', reshape(real(invhess'), [], 1))];

fid = fopen(fullfile(outdir, 'fixtures.csv'), 'w');
fprintf(fid, '# newrat on Smets and Wouters (2007), default set-up, riccati_tol = -1, from the initial values. Written by make_fixtures.m; do not edit.\n');
fprintf(fid, '%s', header);
fprintf(fid, 'run,quantity,index,value\n');
for r = 1:size(summary, 1)
    fprintf(fid, '%s,%s,%d,%.17g\n', summary{r, :});
end
fclose(fid);
fid = fopen(fullfile(outdir, 'parameter_names.csv'), 'w');
fprintf(fid, 'index,name\n');
for i = 1:numel(names)
    fprintf(fid, '%d,%s\n', i, names{i});
end
fclose(fid);
fprintf('make_fixtures: done (full search %d evaluations, %d iterations, %.1f s; replay %d evaluations, %d mr_hessian vectors; restart %d iterations)\n', ...
        na, ita, ta, fcb, size(D, 2), itc);

%% local functions
function [x, hh, gg, fval, igg, hess_info, it, fcount, exitflag] = run_newrat(x0, bounds, options_, maxiter, bayestopt_, args)
hess_info.gstep = options_.gstep;
hess_info.htol = options_.newrat.tolerance.f;   % tolerance.gstep is NaN by default
hess_info.htol_rel = options_.newrat.tolerance.gstep_rel;
hess_info.h1 = options_.gradient_epsilon * ones(numel(x0), 1);
hess_info.robust = options_.newrat.robust;
[x, hh, gg, fval, igg, hess_info, it, fcount, exitflag] = newrat(@dsge_likelihood, x0, [bounds.lb bounds.ub], 0, ...
    options_.newrat.tolerance.f, maxiter, 0, 0, 0, hess_info, bayestopt_.p2, options_.gradient_epsilon, bayestopt_.name', args{:});
end

function rows = add(run, quantity, v)
rows = cell(numel(v), 4);
for k = 1:numel(v)
    rows(k, :) = {run, quantity, k, v(k)};
end
end

function write_trace(outdir, name, names, idx, T, header, what)
fid = fopen(fullfile(outdir, [name '.csv']), 'w');
fprintf(fid, '# Objective evaluations of newrat on Smets and Wouters (2007): %s. Written by make_fixtures.m; do not edit.\n', what);
fprintf(fid, '%s', header);
fprintf(fid, 'eval,%s,fval,info1,info4\n', strjoin(names, ','));
for k = 1:size(T, 1)
    fprintf(fid, '%d,%s\n', idx(k), strjoin(arrayfun(@(v) sprintf('%.17g', v), T(k, :), 'UniformOutput', false), ','));
end
fclose(fid);
end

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

function bounds = estimation_bounds(bayestopt_, estim_params_, M_, options_)
% the bounds estimation uses (matlab/estimation/dynare_estimation_init.m, Dynare 7.2): the prior's
% support combined with the bounds given in estimated_params
bounds = prior_bounds(bayestopt_, options_.prior_trunc);
[~, ~, ~, lb, ub] = set_prior(estim_params_, M_, options_);
bounds.lb = max(bounds.lb, lb);
bounds.ub = min(bounds.ub, ub);
end
