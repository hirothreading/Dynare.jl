% Fixtures for the Smets and Wouters (2007) functionality tests (see README.md): log likelihood,
% log prior and log posterior kernel at three parameter points for two estimation set-ups; the
% smoother, the shock decomposition of y and the first-order solution. Run it through
% run_matlab.sh make_fixtures. Uses MATLAB Dynare 7.2 routines only; no values are typed in here.
%
% Set-ups (both with mode_compute=0 and the mode file usmodel_mode.mat):
%   default   sw2007_default.mod:  Dynare's default filter initialisation (lik_init=1), no presample
%   original  sw2007_original.mod: the options of the original replication file (lik_init=2, presample=4)
% Points: mode_file (xparam1 of usmodel_mode.mat), initial_values (the initial values in
% estimated_params), prior_mean. Likelihoods are given with MATLAB's default riccati_tol (the
% filter switches to its steady state when P converges: quantity loglik) and with riccati_tol=-1
% (the full Kalman filter in every period: loglik_full, as Dynare.jl). The smoother fixtures use
% riccati_tol=-1 (as ../smoother/fixtures_fs2000.csv), set in a verbatim block of a copy of the .mod.

addpath(pwd);
outdir = getenv('OUT_DIR');
% The fixtures are thinned to keep the folder small (README.md): SEL = the 7 observed variables and
% y, c, inve, pinf, w, r, lab; OBS8 = the 7 observed variables and y.
SEL = {'dy', 'dc', 'dinve', 'labobs', 'pinfobs', 'dw', 'robs', 'y', 'c', 'inve', 'pinf', 'w', 'r', 'lab'};
OBS8 = {'dy', 'dc', 'dinve', 'labobs', 'pinfobs', 'dw', 'robs', 'y'};
assert(~isempty(outdir), 'OUT_DIR is not set');
global M_ options_ oo_ estim_params_ bayestopt_
mf = load('usmodel_mode.mat');
tic_all = tic;

setups = {'default', 'sw2007_default'; 'original', 'sw2007_original'};
points = {'mode_file', 'initial_values', 'prior_mean'};
lik_rows = {};
point_rows = {};
ss_rows = {};
log_lines = {};

for s = 1:size(setups, 1)
    setup = setups{s, 1};
    t0 = tic;
    dynare(setups{s, 2}, 'noclearall', 'nograph')
    fprintf('TIMING: dynare %s (plain, with smoother): %.1f s\n', setups{s, 2}, toc(t0));
    names = bayestopt_.name(:);
    assert(numel(names) == numel(mf.xparam1));
    [x_init, ~, ~, ~, ~] = set_prior(estim_params_, M_, options_);
    x = {mf.xparam1(:), x_init(:), bayestopt_.p1(:)};
    if s == 1
        for p = 1:3
            for i = 1:numel(names)
                point_rows(end+1, :) = {points{p}, names{i}, x{p}(i)}; %#ok<SAGROW>
            end
        end
        names1 = names;
    else
        assert(isequal(names, names1), 'parameter order differs between set-ups');
    end
    options_full = options_;
    options_full.riccati_tol = -1;
    fprintf('SETUP %s: presample %d, lik_init %d, riccati_tol %g, kalman_algo %d\n', setup, options_.presample, options_.lik_init, options_.riccati_tol, options_.kalman_algo);
    for p = 1:3
        t0 = tic;
        [fval, info, lprior, ss] = eval_point(x{p}, M_, estim_params_, oo_, options_, bayestopt_);
        [fval_f, info_f] = eval_point(x{p}, M_, estim_params_, oo_, options_full, bayestopt_);
        fprintf('TIMING: two likelihood evaluations at %s: %.2f s\n', points{p}, toc(t0));
        if s == 1 && ~isempty(ss)
            % the steady state dsge_likelihood uses (for a model(linear) it can differ from oo_.steady_state of stoch_simul)
            for i = 1:numel(ss)
                ss_rows(end+1, :) = {points{p}, M_.endo_names{i}, ss(i)}; %#ok<SAGROW>
            end
        end
        lik_rows(end+1, :) = {setup, points{p}, 'info', info(1)};
        lik_rows(end+1, :) = {setup, points{p}, 'info_full', info_f(1)};
        if info(1) ~= 0 || info_f(1) ~= 0
            lik_rows(end+1, :) = {setup, points{p}, 'info_penalty', info(4)};
            log_lines{end+1} = sprintf('%s at %s: dsge_likelihood fails, info = [%s] (full filter: [%s])', setup, points{p}, num2str(info(:)'), num2str(info_f(:)')); %#ok<SAGROW>
        end
        if info(1) == 0
            lik_rows(end+1, :) = {setup, points{p}, 'logprior', lprior};
            lik_rows(end+1, :) = {setup, points{p}, 'loglik', -fval - lprior};
            lik_rows(end+1, :) = {setup, points{p}, 'logpost', -fval};
        end
        if info_f(1) == 0
            lik_rows(end+1, :) = {setup, points{p}, 'loglik_full', -fval_f - lprior};
            lik_rows(end+1, :) = {setup, points{p}, 'logpost_full', -fval_f};
        end
        % the log likelihood as evaluate_likelihood (prior bounds only) computes it
        if info(1) == 0
            clear evaluate_likelihood
            ll = evaluate_likelihood(x{p}, M_, estim_params_, oo_, options_, bayestopt_);
            log_lines{end+1} = sprintf('%s at %s: loglik %.17g; evaluate_likelihood %.17g; difference %.3g', setup, points{p}, -fval - lprior, ll, ll - (-fval - lprior)); %#ok<SAGROW>
            assert(abs(ll - (-fval - lprior)) <= 1e-9 * max(1, abs(ll)), 'eval_point and evaluate_likelihood disagree');
        end
    end
    % the estimation command's own objective at the mode: Laplace approximation
    V = oo_.posterior.optimization.Variance;
    sd = sqrt(diag(V));
    logdet = log(det(V ./ (sd * sd'))) + 2 * sum(log(sd));
    fval_laplace = .5 * numel(sd) * log(2*pi) + .5 * logdet - oo_.MarginalDensity.LaplaceApproximation;
    fval_mode = -lik_rows{find(strcmp(lik_rows(:, 1), setup) & strcmp(lik_rows(:, 2), 'mode_file') & strcmp(lik_rows(:, 3), 'logpost'), 1), 4};
    log_lines{end+1} = sprintf('%s: minus log posterior at the mode-file point %.17g; implied by the estimation command''s Laplace approximation %.17g; difference %.3g', setup, fval_mode, fval_laplace, fval_laplace - fval_mode); %#ok<SAGROW>
    assert(abs(fval_laplace - fval_mode) <= 1e-9 * max(1, abs(fval_mode)), 'the objective differs from the one in the estimation command');
    log_lines{end+1} = sprintf('%s: Laplace approximation of the log data density %.17g', setup, oo_.MarginalDensity.LaplaceApproximation); %#ok<SAGROW>
    lik_rows(end+1, :) = {setup, 'mode_file', 'laplace', oo_.MarginalDensity.LaplaceApproximation};
    full_mode = lik_rows{find(strcmp(lik_rows(:, 1), setup) & strcmp(lik_rows(:, 2), 'mode_file') & strcmp(lik_rows(:, 3), 'logpost_full'), 1), 4};

    %% smoother (and shock decomposition) with riccati_tol = -1, in a copy of the .mod with a verbatim block
    txt = fileread([setups{s, 2} '.mod']);
    assert(numel(strfind(txt, 'estimation(')) == 1);
    txt = strrep(txt, 'estimation(', sprintf('verbatim;\noptions_.riccati_tol = -1;\nend;\nestimation('));
    fid = fopen([setups{s, 2} '_full.mod'], 'w'); fwrite(fid, txt); fclose(fid);
    t0 = tic;
    dynare([setups{s, 2} '_full'], 'noclearall', 'nograph')
    fprintf('TIMING: dynare %s_full (riccati_tol = -1, with smoother): %.1f s\n', setups{s, 2}, toc(t0));
    assert(options_.riccati_tol == -1 && isequal(bayestopt_.name(:), names));
    [fval2, info2] = eval_point(mf.xparam1(:), M_, estim_params_, oo_, options_, bayestopt_);
    assert(info2(1) == 0 && -fval2 == full_mode, 'the riccati_tol=-1 run gives a different log posterior at the mode-file point');
    write_smoother(fullfile(outdir, sprintf('fixtures_smoother_%s.csv', setup)), setup, M_, options_, oo_, SEL, OBS8);
    if strcmp(setup, 'original')
        write_shock_decomposition(fullfile(outdir, 'fixtures_shock_decomposition.csv'), 'y', M_, oo_);
    end
end

%% likelihood and points
fid = open_fixture(fullfile(outdir, 'fixtures_likelihood.csv'), ...
    'Smets and Wouters (2007): log likelihood, log prior and log posterior kernel at three points, for the default and the original estimation set-up (see README.md).');
fprintf(fid, 'setup,point,quantity,value\n');
for r = 1:size(lik_rows, 1)
    fprintf(fid, '%s,%s,%s,%.17g\n', lik_rows{r, :});
end
fclose(fid);
fid = open_fixture(fullfile(outdir, 'fixtures_points.csv'), ...
    'Smets and Wouters (2007): the three parameter vectors of fixtures_likelihood.csv, in MATLAB''s order of the estimated parameters.');
fprintf(fid, 'point,name,value\n');
for r = 1:size(point_rows, 1)
    fprintf(fid, '%s,%s,%.17g\n', point_rows{r, :});
end
fclose(fid);

fid = open_fixture(fullfile(outdir, 'fixtures_steady_state.csv'), ...
    'Smets and Wouters (2007): the steady state that dsge_likelihood uses at the three points of fixtures_points.csv (6th output of dsge_likelihood), endogenous variables in declaration order.');
fprintf(fid, 'point,name,value\n');
for r = 1:size(ss_rows, 1)
    fprintf(fid, '%s,%s,%.17g\n', ss_rows{r, :});
end
fclose(fid);

%% first-order solution
dynare('sw2007_stoch_simul', 'noclearall', 'nograph')
write_stoch_simul(fullfile(outdir, 'fixtures_stoch_simul.csv'), M_, options_, oo_, SEL);

fprintf('\nCHECKS:\n');
for i = 1:numel(log_lines)
    fprintf('  %s\n', log_lines{i});
end
fprintf('TIMING: total %.1f s\n', toc(tic_all));
fprintf('make_fixtures: done\n');

%% ---------------------------------------------------------------------------------------------
function fid = open_fixture(file, what)
fid = fopen(file, 'w');
if what(end) ~= '.', what = [what '.']; end
fprintf(fid, '# %s Written by make_fixtures.m; do not edit.\n', what);
fprintf(fid, '# Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
end

function write_smoother(file, setup, M_, options_, oo_, SEL, OBS8)
% as ../smoother/make_fixtures.m: field,name,step,period,name2,value
fid = open_fixture(file, sprintf(['Smets and Wouters (2007), %s set-up (presample=%d, lik_init=%d, riccati_tol=-1): smoother of the estimation command at the mode-file point. ' ...
                   'Thinned: SmoothedVariables for 14 variables, UpdatedVariables and FilteredVariables for 8, FilteredVariablesKStepAhead (steps 1 and 4) for 8, State_uncertainty diagonal for 14, all shocks (see README.md)'], setup, options_.presample, options_.lik_init));
fprintf(fid, 'field,name,step,period,name2,value\n');
for f = {'SmoothedVariables', 'UpdatedVariables', 'FilteredVariables'}
    if ~isfield(oo_, f{1})
        % FilteredVariables is only stored when filter_step_ahead is given (not in the original set-up)
        fprintf('NOTE: oo_.%s not produced in the %s set-up\n', f{1}, setup);
        assert(strcmp(f{1}, 'FilteredVariables') && isempty(options_.filter_step_ahead));
        continue
    end
    assert(numel(fieldnames(oo_.(f{1}))) == M_.endo_nbr, 'consider_all_endogenous: all endogenous variables expected');
    if strcmp(f{1}, 'SmoothedVariables'), names = SEL; else, names = OBS8; end
    for i = 1:numel(names)
        v = oo_.(f{1}).(names{i});
        for t = 1:numel(v)
            fprintf(fid, '%s,%s,0,%d,,%.17g\n', f{1}, names{i}, t, v(t));
        end
    end
end
names = fieldnames(oo_.SmoothedShocks);
for i = 1:numel(names)
    v = oo_.SmoothedShocks.(names{i});
    for t = 1:numel(v)
        fprintf(fid, 'SmoothedShocks,%s,0,%d,,%.17g\n', names{i}, t, v(t));
    end
end
if ~isempty(options_.filter_step_ahead)
    K = oo_.FilteredVariablesKStepAhead;   % (steps, endogenous in declaration order, periods)
    for s = [1 4]
        assert(options_.filter_step_ahead(s) == s);
        for nm = OBS8
            i = find(strcmp(M_.endo_names, nm{1}));
            for t = 1:size(K, 3)
                fprintf(fid, 'FilteredVariablesKStepAhead,%s,%d,%d,,%.17g\n', nm{1}, s, t, K(s, i, t));
            end
        end
    end
end
if isfield(oo_, 'Smoother') && isfield(oo_.Smoother, 'State_uncertainty')
    U = oo_.Smoother.State_uncertainty;    % (endogenous, endogenous, periods), declaration order
    for nm = SEL
        i = find(strcmp(M_.endo_names, nm{1}));
        for t = 1:size(U, 3)
            fprintf(fid, 'State_uncertainty,%s,0,%d,%s,%.17g\n', nm{1}, t, nm{1}, U(i, i, t));
        end
    end
end
fclose(fid);
end

function write_shock_decomposition(file, var, M_, oo_)
% oo_.shock_decomposition is (endogenous variables in declaration order) x (shocks in
% M_.exo_names order, initial values, smoothed variable) x (periods); see
% matlab/shock_decomposition/shock_decomposition.m
z = oo_.shock_decomposition;
nshocks = M_.exo_nbr;
assert(size(z, 1) == M_.endo_nbr && size(z, 2) == nshocks + 2);
i = find(strcmp(M_.endo_names, var));
assert(isscalar(i));
comps = [M_.exo_names(:); {'initial_values'; 'smoothed'}];
fid = open_fixture(file, sprintf(['Smets and Wouters (2007), original set-up (presample=4, lik_init=2, riccati_tol=-1): oo_.shock_decomposition of %s at the mode-file point. ' ...
                   'Component: a shock, initial_values (smoothed minus the sum of the shocks) or smoothed (the smoothed variable in deviation from its steady state)'], var));
fprintf(fid, 'variable,component,period,value\n');
for c = 1:numel(comps)
    for t = 1:size(z, 3)
        fprintf(fid, '%s,%s,%d,%.17g\n', var, comps{c}, t, z(i, c, t));
    end
end
fclose(fid);
end

function write_stoch_simul(file, M_, options_, oo_, SEL)
dr = oo_.dr;
fid = open_fixture(file, ['Smets and Wouters (2007): stoch_simul(order=1, irf=20) at the calibration of the file. ' ...
                   'Thinned (README.md): variances of all variables, correlations of 14, autocorrelations (diagonal) of all, IRFs of 14. Columns: quantity, name (row variable, shock or parameter), name2 (column variable or shock), index (lag, period, position or order), value']);
fprintf(fid, 'quantity,name,name2,index,value\n');
w = @(q, n, n2, idx, v) fprintf(fid, '%s,%s,%s,%s,%.17g\n', q, n, n2, idx, v);
endo = M_.endo_names(1:M_.endo_nbr);
% parameters and shock standard deviations of the calibration
for i = 1:M_.param_nbr
    w('param', M_.param_names{i}, '', '', M_.params(i));
end
sd = sqrt(diag(M_.Sigma_e));
for i = 1:M_.exo_nbr
    w('stderr', M_.exo_names{i}, '', '', sd(i));
end
% stoch_simul leaves oo_.steady_state at its initial value (zeros) unless `steady` ran before: the
% steady state of the solution is oo_.dr.ys
assert(any(dr.ys ~= 0), 'oo_.dr.ys is all zero');
for i = 1:M_.endo_nbr
    w('steady_state', endo{i}, '', '', dr.ys(i));
end
% decision rule: rows in the decision-rule order, columns the state variables (predetermined, in dr order)
for i = 1:M_.endo_nbr
    w('order_var', endo{dr.order_var(i)}, '', sprintf('%d', i), dr.order_var(i));
end
rows = endo(dr.order_var);
states = endo(dr.order_var(M_.nstatic + (1:M_.nspred)));
assert(isequal(size(dr.ghx), [M_.endo_nbr numel(states)]) && isequal(size(dr.ghu), [M_.endo_nbr M_.exo_nbr]));
for i = 1:M_.endo_nbr
    for j = 1:numel(states)
        w('ghx', rows{i}, states{j}, '', dr.ghx(i, j));
    end
    for j = 1:M_.exo_nbr
        w('ghu', rows{i}, M_.exo_names{j}, '', dr.ghu(i, j));
    end
end
for i = 1:numel(dr.eigval)
    w('eigval_real', '', '', sprintf('%d', i), real(dr.eigval(i)));
    w('eigval_imag', '', '', sprintf('%d', i), imag(dr.eigval(i)));
end
% theoretical moments over var_list = all endogenous variables (declaration order)
V = oo_.var;
assert(isequal(size(V), [M_.orig_endo_nbr M_.orig_endo_nbr]));
names = M_.endo_names(1:M_.orig_endo_nbr);
s = sqrt(diag(V));
for i = 1:numel(names)
    w('variance', names{i}, '', '', V(i, i));
end
isel = cellfun(@(n) find(strcmp(names, n)), SEL);
for i = isel
    for j = isel
        w('correlation', names{i}, names{j}, '', V(i, j) / (s(i) * s(j)));
    end
end
assert(iscell(oo_.autocorr) && numel(oo_.autocorr) == options_.ar);
for k = 1:numel(oo_.autocorr)
    A = oo_.autocorr{k};
    for i = 1:numel(names)
        w('autocorr', names{i}, names{i}, sprintf('%d', k), A(i, i));
    end
end
if isfield(oo_, 'variance_decomposition')
    VD = oo_.variance_decomposition;
    assert(isequal(size(VD), [M_.orig_endo_nbr M_.exo_nbr]));
    for i = 1:numel(names)
        for j = 1:M_.exo_nbr
            w('variance_decomposition', names{i}, M_.exo_names{j}, '', VD(i, j));
        end
    end
else
    fprintf('NOTE: oo_.variance_decomposition not produced\n');
end
nirf = 0;
for i = isel
    for j = 1:M_.exo_nbr
        f = [names{i} '_' M_.exo_names{j}];
        if isfield(oo_.irfs, f)
            v = oo_.irfs.(f);
            for t = 1:numel(v)
                w('irf', names{i}, M_.exo_names{j}, sprintf('%d', t), v(t));
            end
            nirf = nirf + 1;
        end
    end
end
assert(nirf == numel(isel) * M_.exo_nbr, 'some IRFs missing');
fclose(fid);
end
