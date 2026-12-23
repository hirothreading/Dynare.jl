% Fixtures for the OccBin smoother parity test on the NKM model (see README.md, "Smoother fixtures").
% Run it through run_matlab.sh make_smoother_fixtures. Uses MATLAB Dynare 7.2 routines only; no
% expected values are typed in here.
%
% Runs, with MATLAB Dynare 7.2 on copies in a temporary folder:
%   nkm_pkf_smoother.mod  piecewise Kalman filter, its smoother (estimation with mode_file,
%                         mode_compute=0, smoother, consider_all_endogenous, filter_step_ahead=[1:8],
%                         smoothed_state_uncertainty)
%   nkm_ivf_smoother.mod  the same with the inversion filter and smoother_inversion_filter
% and writes
%   fixtures_smoother_pkf.csv, fixtures_smoother_ivf.csv   field,name,step,period,name2,value
%   fixtures_smoother_regimes.csv                          run,history,iteration,period,regime,regimestart
%   fixtures_smoother_pkf_trace.csv                        stage,quantity,name,period,value
%   smoother_checks.txt
% The trace comes from an instrumented copy of +occbin/DSGE_smoother.m (save() lines inserted by
% string replacement) that MATLAB uses instead of the original; the run through the copy is checked
% to give bit-identical results.

% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m: the .orig-72 copies of the locally patched files of the install,
% PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"); the status text goes into the header of each fixture.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
outdir = getenv('OUT_DIR');
t_start = tic;
workdir = pwd;
dynroot = fileparts(which('dynare'));          % <DYNARE_REF>/matlab
chk = {};                                      % lines of smoother_checks.txt
chk{end+1} = sprintf('# OccBin smoother checks on the NKM model. Written by make_smoother_fixtures.m; do not edit.');
chk{end+1} = sprintf('# Dynare %s, MATLAB %s, %s, %s', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
chk{end+1} = sprintf('# Dynare files: %s', stock_status);
chk{end+1} = '';

%% 1. The two runs of the fixtures (original Dynare 7.2 routines)
R.pkf = run_model('nkm_pkf_smoother');
R.ivf = run_model('nkm_ivf_smoother');
assert(R.pkf.M.occbin.constraint_nbr == 1, 'NKM has one constraint');
nobs = R.pkf.options.nobs;
assert(nobs == 120);

%% 2. Check runs: debug = 1 (as NKM.mod), smoother_redux (original routines)
base = fileread('nkm_pkf_smoother.mod');
k = strfind(base, 'estimation(');
assert(numel(k) == 1);
fid = fopen('nkm_pkf_smoother_debug.mod', 'w');
fprintf(fid, '%s', [base(1:k-1) sprintf('verbatim;\noptions_.occbin.smoother.debug=1;\nend;\n') base(k:end)]);
fclose(fid);
R.debug = run_model('nkm_pkf_smoother_debug');

redux = fileread('nkm_pkf_smoother_redux.mod');   % committed file: nkm_pkf_smoother.mod with smoother_redux added
nocomment = @strip_comment_lines;
assert(strcmp(nocomment(strrep(redux, 'smoother, smoother_redux, consider_all_endogenous', 'smoother, consider_all_endogenous')), nocomment(base)), 'nkm_pkf_smoother_redux.mod must differ from nkm_pkf_smoother.mod only by smoother_redux');
R.redux = run_model('nkm_pkf_smoother_redux');

%% 3. Instrumented run of the PKF smoother (copy of +occbin in the current folder)
copyfile(fullfile(dynroot, '+occbin'), fullfile(workdir, '+occbin'));
% the copy of the install's package carries the locally patched solver.m over the stock copy of use_stock_dynare72: put the stock one back
if startsWith(stock_status, 'stock files')
    assert(strcmp(use_stock_dynare72(), stock_status), 'the stock files changed');
end
src = fileread(fullfile(workdir, '+occbin', 'DSGE_smoother.m'));
td = 'getenv(''TRACE_DIR'')';
% (a) right after the first DsgeSmoother call with occbin_options (the realtime pass)
src = replace_once(src, sprintf('if error_indicator(1) || isempty(alphahat0)\n'), sprintf([ ...
    'trace_n = numel(dir(fullfile(%s,''trace_realtime_*.mat'')))+1;\n' ...
    'rt_regime_history = oo_.occbin.smoother.regime_history; rt_error_indicator = error_indicator;\n' ...
    'save(fullfile(%s,sprintf(''trace_realtime_%%d.mat'',trace_n)),''alphahat'',''etahat'',''alphahat0'',''ahat'',''aK'',''P'',''state_uncertainty'',''rt_regime_history'',''rt_error_indicator'');\n' ...
    'if error_indicator(1) || isempty(alphahat0)\n'], td, td));
% (b) inside the while loop, right after its DsgeSmoother call
src = replace_once(src, sprintf('    sto_etahat(iter)={etahat};\n'), sprintf([ ...
    '    sto_etahat(iter)={etahat};\n' ...
    '    save(fullfile(%s,sprintf(''trace_iter_%%d_%%d.mat'',trace_n,iter)),''alphahat'',''etahat'',''alphahat0'');\n'], td));
% (c) convergence flags of the realtime smoother, and whether the conditional smoother branch ran
src = replace_once(src, sprintf('if ~is_realtime_smoother_converged && not(options_.lik_init==2'), sprintf([ ...
    'save(fullfile(%s,sprintf(''trace_flags_%%d.mat'',trace_n)),''is_realtime_smoother_converged'',''is_changed'',''is_realtime_smoother_successful'',''is_last_simulation_converged'');\n' ...
    'if ~is_realtime_smoother_converged && not(options_.lik_init==2'], td));
src = replace_once(src, sprintf('    disp_verbose(sprintf(''OccBin: try conditional smoother iteration.''),options_.verbosity)\n'), sprintf([ ...
    '    disp_verbose(sprintf(''OccBin: try conditional smoother iteration.''),options_.verbosity)\n' ...
    '    fclose(fopen(fullfile(%s,sprintf(''trace_conditional_ran_%%d.txt'',trace_n)),''w''));\n'], td));
src = replace_once(src, sprintf('is_smoother_converged=false;\n'), sprintf([ ...
    'save(fullfile(%s,sprintf(''trace_final_%%d.mat'',trace_n)),''iter'',''is_changed'',''is_periodic'',''is_conditional_smoother_converged'',''maxiter'');\n' ...
    'is_smoother_converged=false;\n'], td));
fid = fopen(fullfile(workdir, '+occbin', 'DSGE_smoother.m'), 'w');
fprintf(fid, '%s', src);
fclose(fid);
setenv('TRACE_DIR', workdir);
clear functions
rehash path
w = which('occbin.DSGE_smoother');
assert(startsWith(w, workdir) || startsWith(w, ['/private' workdir]) || contains(w, workdir), 'instrumented copy not on the path: %s', w);
assert(~startsWith(w, dynroot));
fprintf('occbin.DSGE_smoother resolves to %s\n', w);
R.trace = run_model('nkm_pkf_smoother');
% the instrumented run must reproduce the original bit for bit
for f = {'SmoothedVariables', 'UpdatedVariables', 'FilteredVariables', 'FilteredVariablesKStepAhead', 'SmoothedShocks'}
    assert(isequaln(R.trace.oo.(f{1}), R.pkf.oo.(f{1})), 'instrumented run differs in oo_.%s', f{1});
end
assert(isequaln(R.trace.oo.Smoother.State_uncertainty, R.pkf.oo.Smoother.State_uncertainty), 'instrumented run differs in State_uncertainty');
assert(isequaln(R.trace.oo.occbin.smoother.regime_history, R.pkf.oo.occbin.smoother.regime_history), 'instrumented run differs in regimes');
chk{end+1} = 'Instrumented run (copy of +occbin/DSGE_smoother.m with save() lines): oo_.SmoothedVariables, UpdatedVariables,';
chk{end+1} = '  FilteredVariables, FilteredVariablesKStepAhead, SmoothedShocks, Smoother.State_uncertainty and the final regime history';
chk{end+1} = '  are bit-identical to the run with the original routines (checked with isequaln).';
chk{end+1} = '';

%% 4. Fixture files
write_smoother_csv(fullfile(outdir, 'fixtures_smoother_pkf.csv'), 'PKF', R.pkf, nobs, stock_status);
write_smoother_csv(fullfile(outdir, 'fixtures_smoother_ivf.csv'), 'IVF', R.ivf, nobs, stock_status);
write_smoother_csv(fullfile(outdir, 'fixtures_smoother_pkf_redux.csv'), 'PKF with smoother_redux', R.redux, nobs, stock_status);

%% 5. Regimes
rf = fullfile(outdir, 'fixtures_smoother_regimes.csv');
fid = fopen(rf, 'w');
fprintf(fid, '# OccBin smoother regime histories of the NKM model (one constraint). Written by make_smoother_fixtures.m; do not edit.\n');
fprintf(fid, '# Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
fprintf(fid, '# Dynare files: %s\n', stock_status);
fprintf(fid, '# history: final = oo_.occbin.smoother.regime_history, realtime = realtime_regime_history, iter = a row of regime_history_iter (iteration = its row index).\n');
fprintf(fid, '# period = position in the history (1-based); regime and regimestart are the fields of the OccBin regime structure (space separated).\n');
fprintf(fid, '# history = error_flag, warning_flag, n_iterations: scalar rows, value in the iteration column, period 0 (empty = field not present).\n');
fprintf(fid, 'run,history,iteration,period,regime,regimestart\n');
for run = {'pkf', 'ivf'}
    r = R.(run{1});
    sm = r.oo.occbin.smoother;
    write_regime_rows(fid, run{1}, 'final', 1, sm.regime_history);
    if isfield(sm, 'realtime_regime_history')
        write_regime_rows(fid, run{1}, 'realtime', 1, sm.realtime_regime_history);
    end
    if isfield(sm, 'regime_history_iter')
        h = sm.regime_history_iter;
        for it = 1:size(h, 1)
            write_regime_rows(fid, run{1}, 'iter', it, h(it, :));
        end
    end
    for fl = {'error_flag', 'warning_flag'}
        if isfield(sm, fl{1})
            fprintf(fid, '%s,%s,%d,0,,\n', run{1}, fl{1}, sm.(fl{1}));
        else
            fprintf(fid, '%s,%s,,0,,\n', run{1}, fl{1});
        end
    end
    if isfield(sm, 'regime_history_iter')
        fprintf(fid, '%s,n_iterations,%d,0,,\n', run{1}, size(sm.regime_history_iter, 1) - 1);
    else
        fprintf(fid, '%s,n_iterations,,0,,\n', run{1});
    end
end
fclose(fid);

%% 6. Trace of the PKF run
tr = dir(fullfile(workdir, 'trace_realtime_*.mat'));
assert(numel(tr) == 1, 'expected one call of occbin.DSGE_smoother, found %d', numel(tr));
rt = load(fullfile(workdir, 'trace_realtime_1.mat'));
dr_names = R.trace.M.endo_names(R.trace.oo.dr.order_var);
exo_names = R.trace.M.exo_names;
m = numel(dr_names);
assert(size(rt.alphahat, 1) == m && size(rt.etahat, 1) == numel(exo_names));
tf = fullfile(outdir, 'fixtures_smoother_pkf_trace.csv');
fid = fopen(tf, 'w');
fprintf(fid, '# Intermediate quantities of the PKF run of the OccBin smoother (NKM), from an instrumented copy of matlab/+occbin/DSGE_smoother.m. Written by make_smoother_fixtures.m; do not edit.\n');
fprintf(fid, '# Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
fprintf(fid, '# Dynare files: %s\n', stock_status);
fprintf(fid, '# stage: realtime = the first DsgeSmoother call with occbin_options (regimes from the occbin Kalman update); iter<k> = the DsgeSmoother call of iteration k of the while loop.\n');
fprintf(fid, '# quantity: alphahat = smoothed endogenous variables, alphahat0 = smoothed initial state (period 0), ahat = updated variables a_{t|t} (realtime only),\n');
fprintf(fid, '#   P_diag = diagonal of P (one-step-ahead forecast error variance, periods 1..T+1, realtime only), state_uncertainty_diag = diagonal of the smoothed state variance (realtime only),\n');
fprintf(fid, '#   etahat = smoothed shocks. Endogenous quantities are in decision-rule order (names = M_.endo_names(oo_.dr.order_var)) and are deviations from the steady state (levels minus oo_.dr.ys); shocks are named M_.exo_names.\n');
fprintf(fid, 'stage,quantity,name,period,value\n');
write_trace(fid, 'realtime', 'alphahat', rt.alphahat, dr_names, 1);
write_trace(fid, 'realtime', 'alphahat0', rt.alphahat0, dr_names, 0);
write_trace(fid, 'realtime', 'ahat', rt.ahat, dr_names, 1);
write_trace(fid, 'realtime', 'etahat', rt.etahat, exo_names, 1);
Pd = zeros(m, size(rt.P, 3));
for t = 1:size(rt.P, 3), Pd(:, t) = diag(rt.P(:, :, t)); end
write_trace(fid, 'realtime', 'P_diag', Pd, dr_names, 1);
Sd = zeros(m, size(rt.state_uncertainty, 3));
for t = 1:size(rt.state_uncertainty, 3), Sd(:, t) = diag(rt.state_uncertainty(:, :, t)); end
write_trace(fid, 'realtime', 'state_uncertainty_diag', Sd, dr_names, 1);
it = dir(fullfile(workdir, 'trace_iter_1_*.mat'));
iters = zeros(1, numel(it));
for j = 1:numel(it)
    tok = regexp(it(j).name, 'trace_iter_1_(\d+)\.mat', 'tokens');
    iters(j) = str2double(tok{1}{1});
end
iters = sort(iters);
for kk = iters
    s = load(fullfile(workdir, sprintf('trace_iter_1_%d.mat', kk)));
    stage = sprintf('iter%d', kk);
    write_trace(fid, stage, 'alphahat', s.alphahat, dr_names, 1);
    write_trace(fid, stage, 'alphahat0', s.alphahat0, dr_names, 0);
    write_trace(fid, stage, 'etahat', s.etahat, exo_names, 1);
end
fclose(fid);
fl = load(fullfile(workdir, 'trace_flags_1.mat'));
fin = load(fullfile(workdir, 'trace_final_1.mat'));
cond_ran = exist(fullfile(workdir, 'trace_conditional_ran_1.txt'), 'file') == 2;

%% 7. smoother_checks.txt
sm = R.pkf.oo.occbin.smoother;
rh = sm.regime_history;
bind_final = binding_periods(rh);
rt_rh = sm.realtime_regime_history;
bind_rt = binding_periods(rt_rh);
chk{end+1} = '(i) Binding periods of the PKF smoother';
chk{end+1} = sprintf('  oo_.occbin.smoother.regime_history has %d elements (periods 1..%d), the first-period regime of element t being the regime of period t', numel(rh), numel(rh));
chk{end+1} = sprintf('  (binding when regime(1) == 1 and regimestart(1) == 1).');
chk{end+1} = sprintf('  final smoothed regime: the constraint binds in %d of %d periods: %s', numel(bind_final), nobs, mat2str(bind_final));
chk{end+1} = sprintf('  realtime regime:       the constraint binds in %d of %d periods: %s', numel(bind_rt), nobs, mat2str(bind_rt));
inom = R.pkf.oo.SmoothedVariables.inom;
nb = setdiff(1:nobs, bind_final);
chk{end+1} = sprintf('  smoothed inom in binding periods: min %.17g max %.17g; in the others: min %.17g max %.17g', min(inom(bind_final)), max(inom(bind_final)), min(inom(nb)), max(inom(nb)));
chk{end+1} = sprintf('  periods of the full State_uncertainty matrices: 1, %d (first binding period of the final regime), %d', bind_final(1), nobs);
chk{end+1} = '';
chk{end+1} = '(ii) Iterations and flags of the PKF smoother';
chk{end+1} = sprintf('  loop iteration counter at the end (iter) = %d; rows of regime_history_iter = %d', fin.iter, size(sm.regime_history_iter, 1));
chk{end+1} = sprintf('  error_flag = %d, warning_flag = %d', sm.error_flag, sm.warning_flag);
chk{end+1} = sprintf('  realtime smoother successful = %d, realtime regimes already a fixed point (converged) = %d', fl.is_realtime_smoother_successful, fl.is_realtime_smoother_converged);
chk{end+1} = sprintf('  conditional smoother branch ran = %d, conditional smoother converged = %d', cond_ran, fin.is_conditional_smoother_converged);
chk{end+1} = sprintf('  last simulation converged = %d; is_changed at the end = %d; is_periodic = %d; max_number_of_iterations = %d', fl.is_last_simulation_converged, fin.is_changed, fin.is_periodic, fin.maxiter);
chk{end+1} = sprintf('  final regime equals the realtime regime: %d', isequal(rh, rt_rh));
if size(sm.regime_history_iter, 1) > 1
    for j = 1:size(sm.regime_history_iter, 1)
        chk{end+1} = sprintf('  regime_history_iter row %d binds in periods %s', j, mat2str(binding_periods(sm.regime_history_iter(j, :))));
    end
end
chk{end+1} = sprintf('  IVF run: smoother fields in oo_.occbin.smoother: %s', strjoin(fieldnames(R.ivf.oo.occbin.smoother)', ', '));
chk{end+1} = sprintf('  IVF run: regime_history has %d elements; the constraint binds in %d periods: %s', numel(R.ivf.oo.occbin.smoother.regime_history), numel(binding_periods(R.ivf.oo.occbin.smoother.regime_history)), mat2str(binding_periods(R.ivf.oo.occbin.smoother.regime_history)));
chk{end+1} = '';
chk{end+1} = '(iii) options_.occbin.smoother.debug = 1 (as in NKM.mod) versus the default';
for f = {'SmoothedVariables', 'SmoothedShocks', 'UpdatedVariables', 'FilteredVariables'}
    chk{end+1} = sprintf('  oo_.%s: identical = %d, max abs difference = %.3g', f{1}, isequaln(R.debug.oo.(f{1}), R.pkf.oo.(f{1})), maxabsdiff_struct(R.debug.oo.(f{1}), R.pkf.oo.(f{1})));
end
chk{end+1} = sprintf('  oo_.Smoother.State_uncertainty: identical = %d, max abs difference = %.3g', isequaln(R.debug.oo.Smoother.State_uncertainty, R.pkf.oo.Smoother.State_uncertainty), max(abs(R.debug.oo.Smoother.State_uncertainty(:) - R.pkf.oo.Smoother.State_uncertainty(:))));
chk{end+1} = sprintf('  final regime history identical = %d; regime_history_iter identical = %d', isequal(R.debug.oo.occbin.smoother.regime_history, sm.regime_history), isequal(R.debug.oo.occbin.smoother.regime_history_iter, sm.regime_history_iter));
chk{end+1} = '';
chk{end+1} = '(iv) smoother_redux versus the full run (NKM.mod requires every difference below 1e-10)';
for f = {'SmoothedVariables', 'UpdatedVariables', 'FilteredVariables'}
    chk{end+1} = sprintf('  oo_.%s: max abs difference = %.3g', f{1}, maxabsdiff_struct(R.redux.oo.(f{1}), R.pkf.oo.(f{1})));
end
a = R.redux.oo.FilteredVariablesKStepAhead; b = R.pkf.oo.FilteredVariablesKStepAhead;
chk{end+1} = sprintf('  oo_.FilteredVariablesKStepAhead: sizes %s and %s, max abs difference = %.3g', mat2str(size(a)), mat2str(size(b)), max(abs(a(:) - b(:))));
chk{end+1} = sprintf('  oo_.SmoothedShocks: max abs difference = %.3g', maxabsdiff_struct(R.redux.oo.SmoothedShocks, R.pkf.oo.SmoothedShocks));
Ur = R.redux.oo.Smoother.State_uncertainty; Uf = R.pkf.oo.Smoother.State_uncertainty;
D = abs(Ur - Uf);
[mx, ix] = max(D(:));
[ii, jj, tt] = ind2sub(size(D), ix);
dd = zeros(size(D, 1), size(D, 3));
for t = 1:size(D, 3), dd(:, t) = diag(D(:, :, t)); end
chk{end+1} = sprintf('  oo_.Smoother.State_uncertainty (not checked by NKM.mod): max abs difference = %.3g at (%s, %s, period %d), full value %.6g, redux value %.6g; max over the diagonals = %.3g; max in period 1 = %.3g, in period %d = %.3g', ...
    mx, R.pkf.M.endo_names{ii}, R.pkf.M.endo_names{jj}, tt, Uf(ix), Ur(ix), max(dd(:)), max(reshape(D(:, :, 1), [], 1)), nobs, max(reshape(D(:, :, nobs), [], 1)));
chk{end+1} = sprintf('  final regime history identical = %d', isequal(R.redux.oo.occbin.smoother.regime_history, sm.regime_history));
chk{end+1} = '';
chk{end+1} = '(v) PKF versus IVF (information only)';
chk{end+1} = sprintf('  oo_.SmoothedVariables: max abs difference = %.3g', maxabsdiff_struct(R.pkf.oo.SmoothedVariables, R.ivf.oo.SmoothedVariables));
chk{end+1} = sprintf('  oo_.SmoothedShocks: max abs difference = %.3g', maxabsdiff_struct(R.pkf.oo.SmoothedShocks, R.ivf.oo.SmoothedShocks));
chk{end+1} = '';
chk{end+1} = '(vi) Fields written for each run (fixtures_smoother_*.csv); all-NaN fields are not written';
chk{end+1} = sprintf('  PKF oo_ fields: %s', strjoin(fieldnames(R.pkf.oo)', ', '));
chk{end+1} = sprintf('  IVF oo_ fields: %s', strjoin(fieldnames(R.ivf.oo)', ', '));
chk{end+1} = sprintf('  IVF oo_.Smoother fields: %s', strjoin(fieldnames(R.ivf.oo.Smoother)', ', '));
chk{end+1} = sprintf('  IVF UpdatedVariables all NaN: %d', all(isnan(structfun(@(x) x(1), R.ivf.oo.UpdatedVariables))));
chk{end+1} = sprintf('  IVF has FilteredVariables: %d, FilteredVariablesKStepAhead: %d, Smoother.State_uncertainty: %d', isfield(R.ivf.oo, 'FilteredVariables'), isfield(R.ivf.oo, 'FilteredVariablesKStepAhead'), isfield(R.ivf.oo.Smoother, 'State_uncertainty'));
chk{end+1} = '';
chk{end+1} = sprintf('Computing time of make_smoother_fixtures (5 Dynare runs): %.0f s', toc(t_start));
fid = fopen(fullfile(outdir, 'smoother_checks.txt'), 'w');
fprintf(fid, '%s\n', strjoin(chk, newline));
fclose(fid);
fprintf('%s\n', strjoin(chk, newline));
fprintf('make_smoother_fixtures: done\n');

%% local functions
function r = run_model(name)
% Runs a .mod file with a clean state: dynare's noclearall keeps oo_ (and M_) of the previous run,
% so results of an earlier run (e.g. oo_.occbin.*) would otherwise leak into this one.
clear global M_ oo_ options_ estim_params_ bayestopt_ dataset_ dataset_info estimation_info
dynare(name, 'noclearall', 'nograph')
global M_ oo_ options_
r.M = M_;
r.oo = oo_;
r.options = options_;
end

function s = replace_once(s, anchor, new)
k = strfind(s, anchor);
assert(numel(k) == 1, 'anchor found %d times: %s', numel(k), anchor);
s = [s(1:k-1) new s(k+numel(anchor):end)];
end

function d = maxabsdiff_struct(a, b)
d = 0;
f = fieldnames(a);
for i = 1:numel(f)
    d = max(d, max(abs(a.(f{i})(:) - b.(f{i})(:))));
end
end

function b = binding_periods(rh)
% periods t whose regime structure says "binding now" (regime(1) == 1 starting at 1)
b = [];
for t = 1:numel(rh)
    if rh(t).regime(1) == 1 && rh(t).regimestart(1) == 1
        b(end+1) = t; %#ok<AGROW>
    end
end
end

function write_regime_rows(fid, run, history, iteration, rh)
for t = 1:numel(rh)
    fprintf(fid, '%s,%s,%d,%d,%s,%s\n', run, history, iteration, t, sprintf('%d ', rh(t).regime(:)'), sprintf('%d ', rh(t).regimestart(:)'));
end
end

function write_trace(fid, stage, quantity, X, names, first_period)
for i = 1:size(X, 1)
    for t = 1:size(X, 2)
        fprintf(fid, '%s,%s,%s,%d,%.17g\n', stage, quantity, names{i}, first_period + t - 1, X(i, t));
    end
end
end

function write_smoother_csv(file, label, r, nobs, stock_status)
M_ = r.M; options_ = r.options; oo_ = r.oo;
fid = fopen(file, 'w');
fprintf(fid, '# OccBin smoother of MATLAB Dynare 7.2''s estimation command, NKM model, %s run, mode_file = NKM_mh_mode_saved, mode_compute = 0 (see README.md). Written by make_smoother_fixtures.m; do not edit.\n', label);
fprintf(fid, '# Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
fprintf(fid, '# Dynare files: %s\n', stock_status);
fprintf(fid, '# Levels (steady state added), as stored in oo_. linear_* = oo_.occbin.linear_smoother.* (the linear smoother, before the OccBin iterations). all-NaN fields are not written.\n');
written = {};
put = @(field, name, step, period, name2, v) fprintf(fid, '%s,%s,%d,%d,%s,%.17g\n', field, name, step, period, name2, v);
% the periods of the full State_uncertainty matrices: 1, first binding period of the final regime, last
rh = oo_.occbin.smoother.regime_history;
bp = [];
for t = 1:numel(rh)
    if rh(t).regime(1) == 1 && rh(t).regimestart(1) == 1, bp(end+1) = t; end %#ok<AGROW>
end
full_periods = unique([1 bp(1) nobs]);
fprintf(fid, '# State_uncertainty: diagonal in every period; full matrix (off-diagonal entries, name2 = column variable) in periods %s.\n', strjoin(string(full_periods), ' '));
fprintf(fid, 'field,name,step,period,name2,value\n');
for f = {'SmoothedVariables', 'UpdatedVariables', 'FilteredVariables'}
    if isfield(oo_, f{1})
        names = fieldnames(oo_.(f{1}));
        for i = 1:numel(names)
            v = oo_.(f{1}).(names{i});
            if all(isnan(v)), continue, end
            for t = 1:numel(v), put(f{1}, names{i}, 0, t, '', v(t)); end
        end
        written{end+1} = f{1}; %#ok<AGROW>
    end
end
if isfield(oo_, 'SmoothedShocks')
    names = fieldnames(oo_.SmoothedShocks);
    for i = 1:numel(names)
        v = oo_.SmoothedShocks.(names{i});
        for t = 1:numel(v), put('SmoothedShocks', names{i}, 0, t, '', v(t)); end
    end
    written{end+1} = 'SmoothedShocks';
end
if isfield(oo_, 'FilteredVariablesKStepAhead')
    K = oo_.FilteredVariablesKStepAhead;   % (steps, endogenous in declaration order, periods)
    for s = 1:size(K, 1)
        step = options_.filter_step_ahead(s);
        for i = 1:size(K, 2)
            for t = 1:size(K, 3), put('FilteredVariablesKStepAhead', M_.endo_names{i}, step, t, '', K(s, i, t)); end
        end
    end
    written{end+1} = 'FilteredVariablesKStepAhead';
end
if isfield(oo_, 'Smoother') && isfield(oo_.Smoother, 'State_uncertainty')
    U = oo_.Smoother.State_uncertainty;    % (endogenous, endogenous, periods), declaration order
    for t = 1:size(U, 3)
        for i = 1:size(U, 1), put('State_uncertainty', M_.endo_names{i}, 0, t, M_.endo_names{i}, U(i, i, t)); end
    end
    for t = full_periods
        for i = 1:size(U, 1)
            for j = 1:size(U, 1)
                if i ~= j, put('State_uncertainty', M_.endo_names{i}, 0, t, M_.endo_names{j}, U(i, j, t)); end
            end
        end
    end
    written{end+1} = 'State_uncertainty';
end
if isfield(oo_, 'Smoother') && isfield(oo_.Smoother, 'Init_State')
    names = fieldnames(oo_.Smoother.Init_State);
    for i = 1:numel(names)
        put('Init_State', names{i}, 0, 0, '', oo_.Smoother.Init_State.(names{i})(1));
    end
    written{end+1} = 'Init_State';
end
if isfield(oo_, 'occbin') && isfield(oo_.occbin, 'linear_smoother')
    ls = oo_.occbin.linear_smoother;
    for f = {'SmoothedVariables', 'UpdatedVariables', 'SmoothedShocks'}
        if isfield(ls, f{1})
            names = fieldnames(ls.(f{1}));
            for i = 1:numel(names)
                v = ls.(f{1}).(names{i});
                if all(isnan(v)), continue, end
                for t = 1:numel(v), put(['linear_' f{1}], names{i}, 0, t, '', v(t)); end
            end
            written{end+1} = ['linear_' f{1}]; %#ok<AGROW>
        end
    end
end
% scalars MATLAB reports at the mode-file point
if isfield(oo_, 'posterior') && isfield(oo_.posterior, 'optimization') && isfield(oo_.posterior.optimization, 'log_density') && ~isempty(oo_.posterior.optimization.log_density)
    put('scalar', 'log_density', 0, 0, '', oo_.posterior.optimization.log_density);
    written{end+1} = 'scalar:log_density';
end
if isfield(oo_, 'MarginalDensity') && isfield(oo_.MarginalDensity, 'LaplaceApproximation')
    put('scalar', 'LaplaceApproximation', 0, 0, '', oo_.MarginalDensity.LaplaceApproximation);
    written{end+1} = 'scalar:LaplaceApproximation';
end
fclose(fid);
fprintf('%s: wrote %s (%s)\n', file, label, strjoin(written, ', '));
end

function out = strip_comment_lines(x)
lines = regexp(x, '[^\n]*', 'match');
lines = cellfun(@strtrim, lines, 'UniformOutput', false);
lines = lines(~startsWith(lines, '//'));
out = strjoin(lines, newline);
end
