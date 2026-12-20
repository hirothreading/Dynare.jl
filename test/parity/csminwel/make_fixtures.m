% Fixtures for the csminwel parity test (mode_compute = 4) and for the optim option of newrat
% (see README.md). Run it through run_matlab.sh. Uses MATLAB Dynare 7.2 routines only; no expected
% values are typed in here.
%
% Every objective evaluation made through penalty_objective_function is logged by a copy of that
% file, written into the (temporary) current folder, which MATLAB uses instead of the original:
% the copy differs by one added line (as in ../newrat/make_fixtures.m).

outdir = getenv('OUT_DIR');
dynare_config();
dynare_root = fileparts(which('dynare'));
global CSMINWEL_TRACE
src = fileread(fullfile(dynare_root, 'optimization', 'penalty_objective_function.m'));
anchor = sprintf('if info(1)\n    fval = base_penalty + info(4);\nend');
assert(numel(strfind(src, anchor)) == 1, 'trace anchor not found');
probe = ['global CSMINWEL_TRACE CSMINWEL_DLIK CSMINWEL_RECORD_DLIK; info4_ = 0; if numel(info) >= 4, info4_ = info(4); end; ' ...
         'CSMINWEL_TRACE(end+1, :) = [x(:)'' fval info(1) info4_]; ' ...
         'if isequal(CSMINWEL_RECORD_DLIK, true), CSMINWEL_DLIK{end+1} = arg1(:)''; end' newline];
fid = fopen('penalty_objective_function.m', 'w');
fwrite(fid, strrep(src, anchor, [anchor newline probe]));
fclose(fid);
clear functions
rehash
assert(startsWith(which('penalty_objective_function'), pwd), 'the copy is not used');

global SUMMARY OUTDIR
SUMMARY = {};
OUTDIR = outdir;

%% MATLAB's random numbers with rng(0, 'twister'), the stream csminwel1 draws from below
rng(0, 'twister');
add('rand', 'twister_seed0', rand(400, 1));

%% 1. closed-form objective (../newrat/toy_objective.m)
x0 = [1; 0.5; 1];
names = {'x1', 'x2', 'x3'};
[fval0, ~, ~] = penalty_objective_function(x0, @toy_objective, 1e8);
[g0, badg0] = numgrad2(@toy_objective, fval0, x0, 1e8, 1e-6);
add('toy', 'numgrad2_g', g0); add('toy', 'numgrad2_badg', badg0);
run_csminwel('toy', @toy_objective, x0, 1e-4 * eye(3), 1e-7, 1000, names);
run_csminwel('toy_maxiter2', @toy_objective, x0, 1e-4 * eye(3), 1e-7, 2, names);
run_csminwel('toy_tolfun', @toy_objective, x0, 1e-4 * eye(3), 1e-2, 1000, names);

% newrat with the options optim sets (MaxIter, TolFun), on the closed-form objective
global CSMINWEL_DLIK CSMINWEL_RECORD_DLIK
bnd = [-5 * ones(3, 1), 5 * ones(3, 1)];
add('newrat_toy_maxiter2', 'lb', bnd(:, 1)); add('newrat_toy_maxiter2', 'ub', bnd(:, 2));
CSMINWEL_DLIK = {};
CSMINWEL_RECORD_DLIK = true;
run_newrat_toy('newrat_toy_maxiter2', x0, bnd, names, 1e-5, 2);
write_dlik('newrat_toy_maxiter2');
CSMINWEL_DLIK = {};
run_newrat_toy('newrat_toy_tolfun', x0, bnd, names, 1e-1, 1000);
write_dlik('newrat_toy_tolfun');
CSMINWEL_RECORD_DLIK = false;

%% 2. fs2000_rho005 with riccati_tol = -1, from the prior mean
CSMINWEL_TRACE = [];   % the estimation command evaluates the objective too (newrat)
dynare('fs2000_rho005', 'noclearall', 'nograph')
[dataset_, dataset_info] = makedataset(options_);
options_ = select_qz_criterium_value(options_);
bounds = estimation_bounds(bayestopt_, estim_params_, M_, options_);
options_.riccati_tol = -1;
run_csminwel('fs2000', @dsge_likelihood, bayestopt_.p1, 1e-4 * eye(numel(bayestopt_.p1)), 1e-7, 1000, bayestopt_.name', ...
             dataset_, dataset_info, options_, M_, estim_params_, bayestopt_, bounds, oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);

%% 3. Smets and Wouters (2007), default set-up, riccati_tol = -1, from the initial values
CSMINWEL_TRACE = [];
dynare('sw2007_default', 'noclearall', 'nograph')
[dataset_, dataset_info] = makedataset(options_);
options_ = select_qz_criterium_value(options_);
bounds = estimation_bounds(bayestopt_, estim_params_, M_, options_);
options_.riccati_tol = -1;
xinit = set_prior(estim_params_, M_, options_);
run_csminwel('sw2007', @dsge_likelihood, xinit, 1e-4 * eye(numel(xinit)), 1e-7, 1000, bayestopt_.name', ...
             dataset_, dataset_info, options_, M_, estim_params_, bayestopt_, bounds, oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);

write_fixtures();
fprintf('make_fixtures: done\n');

%% local functions
function add(run, quantity, v)
global SUMMARY
for k = 1:numel(v)
    SUMMARY(end+1, :) = {run, quantity, k, v(k)};
end
end

function run_csminwel(run, objective, x0, H0, crit, nit, names, varargin)
global CSMINWEL_TRACE OUTDIR
CSMINWEL_TRACE = [];
rng(0, 'twister');   % csminwel1 draws random numbers only in its "cliff" branch
t0 = tic;
[fh, xh, gh, H, itct, fcount, retcodeh, message] = csminwel1(objective, x0, H0, [], crit, nit, 2, 1e-6, 0, 0, varargin{:});
fprintf('%s: %s, %d iterations, %d evaluations, %.1f s, f = %.17g\n', run, message, itct, fcount, toc(t0), fh);
add(run, 'x0', x0); add(run, 'crit', crit); add(run, 'nit', nit);
add(run, 'x', xh); add(run, 'fval', fh); add(run, 'g', gh); add(run, 'H', H(:));
add(run, 'iterations', itct); add(run, 'fcount', fcount); add(run, 'retcode', retcodeh);
add(run, 'trace_length', size(CSMINWEL_TRACE, 1));
write_trace(run, names);
end

function run_newrat_toy(run, x0, bnd, names, crit, nit)
global CSMINWEL_TRACE
CSMINWEL_TRACE = [];
hess_info.gstep = [1e-2; 1.0];
hess_info.htol = crit;   % tolerance.gstep is NaN: dynare_minimize_objective.m uses tolerance.f
hess_info.htol_rel = NaN;
hess_info.h1 = 1e-6 * ones(3, 1);
hess_info.robust = false;
[xh, hh, gg, fval, igg, hess_info, iterations, fcount, exitflag, message] = ...
    newrat(@toy_objective, x0, bnd, 0, crit, nit, 0, 0, 0, hess_info, NaN(3, 1), 1e-6, names);
fprintf('%s: %s, %d iterations, %d evaluations, f = %.17g\n', run, message, iterations, fcount, fval);
add(run, 'x0', x0); add(run, 'crit', crit); add(run, 'nit', nit);
add(run, 'x', xh); add(run, 'fval', fval); add(run, 'iterations', iterations); add(run, 'fcount', fcount);
add(run, 'exitflag', exitflag);
write_trace(run, names);
end

function write_dlik(run)
global CSMINWEL_DLIK OUTDIR
fid = fopen(fullfile(OUTDIR, ['trace_' run '_dlik.csv']), 'w');
fprintf(fid, '# Per-period vector [-log prior; terms] of each evaluation of trace_%s.csv. Written by make_fixtures.m; do not edit.\n', run);
fprintf(fid, 'eval,%s\n', strjoin(arrayfun(@(k) sprintf('d%d', k), 1:numel(CSMINWEL_DLIK{1}), 'UniformOutput', false), ','));
for k = 1:numel(CSMINWEL_DLIK)
    fprintf(fid, '%d,%s\n', k, strjoin(arrayfun(@(v) sprintf('%.17g', v), CSMINWEL_DLIK{k}, 'UniformOutput', false), ','));
end
fclose(fid);
end

function write_trace(run, names)
global CSMINWEL_TRACE OUTDIR
fid_ = fopen(fullfile(OUTDIR, ['trace_' run '.csv']), 'w');
fprintf(fid_, '# Objective evaluations of the optimizer (%s), in order. Written by make_fixtures.m; do not edit.\n', run);
fprintf(fid_, '# Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
fprintf(fid_, 'eval,%s,fval,info1,info4\n', strjoin(names, ','));
for k = 1:size(CSMINWEL_TRACE, 1)
    fprintf(fid_, '%d,%s\n', k, strjoin(arrayfun(@(v) sprintf('%.17g', v), CSMINWEL_TRACE(k, :), 'UniformOutput', false), ','));
end
fclose(fid_);
end

function bounds = estimation_bounds(bayestopt_, estim_params_, M_, options_)
% the bounds estimation uses (matlab/estimation/dynare_estimation_init.m, Dynare 7.2): the prior's
% support combined with the bounds given in estimated_params
bounds = prior_bounds(bayestopt_, options_.prior_trunc);
[~, ~, ~, lb, ub] = set_prior(estim_params_, M_, options_);
bounds.lb = max(bounds.lb, lb);
bounds.ub = min(bounds.ub, ub);
end

function write_fixtures()
global SUMMARY OUTDIR
fid_ = fopen(fullfile(OUTDIR, 'fixtures.csv'), 'w');
fprintf(fid_, '# Results of csminwel1 (and newrat with optim settings) on the runs of make_fixtures.m. Written by make_fixtures.m; do not edit.\n');
fprintf(fid_, '# Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
fprintf(fid_, 'run,quantity,index,value\n');
for k = 1:size(SUMMARY, 1)
    fprintf(fid_, '%s,%s,%d,%.17g\n', SUMMARY{k, 1}, SUMMARY{k, 2}, SUMMARY{k, 3}, double(SUMMARY{k, 4}));
end
fclose(fid_);
end
