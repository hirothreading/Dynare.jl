% Fixtures for the Smets and Wouters (2007) cases of the mode_file parity test (see README.md,
% section "Smets and Wouters (2007)"). Run it through run_matlab_sw2007.sh. Uses MATLAB Dynare 7.2
% routines only; no expected values are typed in here. MATLAB's default options throughout (in
% particular riccati_tol = 1e-6: with this model the filter does not reach the steady-state switch
% at the points of ../sw2007).
%
% Model: ../sw2007/sw2007_common.inc, default set-up (lik_init = 1, no presample), data
% ../sw2007/usmodel_data.csv (first_obs = 1, the 230 observations).
% 1. A newrat mode search (mode_compute = 5, mh_replic = 0) from the initial values of
%    estimated_params; its mode file (<model>/Output/<model>_mode.mat) is copied to the fixtures
%    as sw_newrat_mode.mat (also the starting point of the MCMCs of ../mcmc_options/sw_*.mod).
% 2. Variants of that file (built from it, not typed in):
%    - sw_reversed_mode.mat:  the parameters in reverse order;
%    - sw_old_names_mode.mat: the shocks' standard deviations named without "stderr " (older Dynare);
%    - sw_extra_mode.mat:     an extra parameter that the model doesn't estimate, with nonzero Hessian
%      terms linking it to the others (restricting hh and restricting its inverse then differ);
%    - sw_partial_mode.mat:   eight parameters (4 shocks' standard deviations, 4 structural
%      parameters) and the extra one.
% 3. For each of the first four files, the estimation command with mode_compute = 0,
%    mode_file = <file>, mh_replic = 0: the mode, oo_.posterior.optimization.Variance, the Laplace
%    approximation, and the log posterior kernel at the mode (eval_point.m of ../sw2007:
%    dsge_likelihood with the estimation's bounds).
% 4. For sw_partial_mode.mat with mode_compute = 5, the starting point of the mode search
%    (dynare_estimation_init.m's xparam1; with mode_compute = 0 MATLAB refuses this file).
%
% sw_fixtures.csv: two '#' lines, then rows 'case,quantity,values...' (values %.17g; the variance
% row-major, 36 x 36; a case whose variance is identical to an earlier case's gets a row
% 'case,variance_equals,<earlier case>' instead).

outdir = getenv('OUT_DIR');
global M_ options_ oo_ estim_params_ bayestopt_

t0 = tic;
run_estimation('sw_newrat', 'estimation(datafile=''usmodel_data.csv'', first_obs=1, mh_replic=0, plot_priors=0, nograph, nodiagnostic, mode_compute=5);');
newrat_seconds = toc(t0);
newrat_info = oo_.posterior.optimization.optimization_info;
copyfile(fullfile('sw_newrat', 'Output', 'sw_newrat_mode.mat'), 'sw_newrat_mode.mat');
m = load('sw_newrat_mode.mat');
n = numel(m.xparam1);

xparam1 = m.xparam1(end:-1:1); hh = m.hh(end:-1:1, end:-1:1); parameter_names = m.parameter_names(end:-1:1); fval = m.fval;
save('sw_reversed_mode.mat', 'xparam1', 'hh', 'parameter_names', 'fval');

xparam1 = m.xparam1; hh = m.hh; fval = m.fval;
parameter_names = regexprep(m.parameter_names, '^stderr ', '');
assert(~isequal(parameter_names, m.parameter_names), 'no stderr parameter in the mode file');
save('sw_old_names_mode.mat', 'xparam1', 'hh', 'parameter_names', 'fval');

hsd = sqrt(diag(m.hh));
c = 0.1 * hsd;                       % the extra parameter's Hessian terms
xparam1 = [m.xparam1; 0.5];
hh = [m.hh, c; c', 1];
parameter_names = [m.parameter_names; {'extra_param'}];
fval = m.fval;
save('sw_extra_mode.mat', 'xparam1', 'hh', 'parameter_names', 'fval');

k = [1:4, 10, 15, 20, 30, n + 1];
xparam1 = xparam1(k); hh = hh(k, k); parameter_names = parameter_names(k);
save('sw_partial_mode.mat', 'xparam1', 'hh', 'parameter_names', 'fval');

for f = {'sw_newrat_mode.mat', 'sw_reversed_mode.mat', 'sw_old_names_mode.mat', 'sw_extra_mode.mat', 'sw_partial_mode.mat'}
    copyfile(f{1}, fullfile(outdir, f{1}));
end

fid = fopen(fullfile(outdir, 'sw_fixtures.csv'), 'w');
fx('header', fid, sprintf(['mode_file in MATLAB Dynare 7.2''s estimation command, Smets and Wouters (2007), MATLAB''s default options (see README.md); ' ...
                           'newrat search %.0f s, %d iterations, %d evaluations'], newrat_seconds, newrat_info.iterations, newrat_info.funcCount), ...
   'make_fixtures_sw2007.m');
fprintf(fid, 'newrat,fval,%.17g\n', m.fval);
cases = {'as_saved', 'sw_newrat_mode'; 'reversed', 'sw_reversed_mode'; ...
         'old_names', 'sw_old_names_mode'; 'extra', '''sw_extra_mode.mat'''};
written = {};
for c = 1:size(cases, 1)
    name = cases{c, 1};
    run_estimation(['sw_' name], sprintf('estimation(datafile=''usmodel_data.csv'', first_obs=1, mh_replic=0, plot_priors=0, nograph, nodiagnostic, mode_compute=0, mode_file=%s);', cases{c, 2}));
    mode = oo_.posterior.optimization.mode;
    V = oo_.posterior.optimization.Variance;
    fprintf(fid, '%s,names,%s\n', name, strjoin(bayestopt_.name', ','));
    fx('row', fid, sprintf('%s,mode', name), mode);
    same = '';
    for w = 1:size(written, 1)
        if isequal(V, written{w, 2}), same = written{w, 1}; break, end
    end
    if isempty(same)
        fx('row', fid, sprintf('%s,variance', name), V');    % row-major
        written(end + 1, :) = {name, V}; %#ok<SAGROW>
    else
        fprintf(fid, '%s,variance_equals,%s\n', name, same);
    end
    fx('row', fid, sprintf('%s,laplace', name), oo_.MarginalDensity.LaplaceApproximation);
    [fval, info] = eval_point(mode, M_, estim_params_, oo_, options_, bayestopt_);
    assert(info(1) == 0, 'dsge_likelihood failed at the mode');
    fx('row', fid, sprintf('%s,logpost', name), -fval);
end

% the starting point of the mode search with sw_partial_mode.mat
options_.mode_file = 'sw_partial_mode';
options_.mode_compute = 5;
[~, ~, xparam1] = dynare_estimation_init(char(0, 0), M_.dname, 0, M_, options_, oo_, estim_params_, bayestopt_);
fprintf(fid, 'partial_start,names,%s\n', strjoin(bayestopt_.name', ','));
fx('row', fid, 'partial_start,start', xparam1);
fclose(fid);
fprintf('make_fixtures_sw2007: done\n');

function run_estimation(name, estimation_line)
% sw2007_common.inc with this estimation statement (MATLAB's default options)
fid = fopen([name '.mod'], 'w');
fprintf(fid, '@#include "sw2007_common.inc"\n%s\n', estimation_line);
fclose(fid);
dynare(name, 'noclearall', 'nograph')
end
