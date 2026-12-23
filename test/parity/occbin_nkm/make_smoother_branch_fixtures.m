% Fixtures for the branches of MATLAB Dynare 7.2's OccBin smoother (see README.md, "Smoother branches").
% Run it through run_matlab.sh make_smoother_branch_fixtures (needs smoother_branch_scan.csv, made by
% scan_smoother_branches.m). Uses MATLAB Dynare 7.2 routines only; no expected values are typed in here.
%
% Chooses up to 6 points of smoother_branch_scan.csv, by the rule in PATTERNS below (the first point of the
% scan whose path matches each pattern, in this order), and for each point runs
%   (1) the estimation command of nkm_pkf_smoother.mod with a mode file holding that point
%       (original Dynare 7.2 routines),
%   (2) the same with the instrumented +occbin/DSGE_smoother.m (smoother_instrument.m),
%   (3) a direct call of occbin.DSGE_smoother and store_smoother_results as scan_smoother_branches.m does,
% asserts that (1), (2), (3) give bit-identical oo_ results, and writes
%   fixtures_smoother_branches.csv           draw,field,name,step,period,name2,value   (what oo_ holds after the command)
%   fixtures_smoother_branches_regimes.csv   draw,history,iteration,period,regime,regimestart (+ flag rows)
%   fixtures_smoother_branches_trace.csv     draw,stage,quantity,name,period,value
%   fixtures_smoother_branches_trace_regimes.csv  draw,stage,direction,period,regime,regimestart
%   fixtures_smoother_branches_points.csv    draw,name,value
%   smoother_branch_checks.txt

% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m: the .orig-72 copies of the locally patched files of the install,
% PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"); the status text goes into the header of each fixture.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
PATTERNS = {'^warning_320', '^conditional_converged$', '^warning_322', '^error_flag_', '^conditional_converged$', '^warning_321', '^loop_converged'};
MAXPOINTS = 6;

outdir = getenv('OUT_DIR');
workdir = pwd;
dynroot = fileparts(which('dynare'));
t_total = tic;
chk = {};
chk{end+1} = '# Checks of the OccBin smoother branch fixtures. Written by make_smoother_branch_fixtures.m; do not edit.';
chk{end+1} = sprintf('# Dynare %s, MATLAB %s, %s, %s', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
chk{end+1} = sprintf('# Dynare files: %s', stock_status);
chk{end+1} = '';

scan = readtable('smoother_branch_scan.csv', 'CommentStyle', '#', 'TextType', 'string', 'ReadVariableNames', true);
scan.draw = string(scan.draw);
S = run_model('nkm_pkf_smoother');
S = prepare_state(S);
names = S.bayestopt.name(:)';
assert(isequal(scan.Properties.VariableNames(2:10), names));

% choose
chosen = [];
for p = 1:numel(PATTERNS)
    idx = find(~cellfun(@isempty, regexp(cellstr(scan.path), PATTERNS{p}, 'once')) & (ismissing(string(scan.exception)) | string(scan.exception) == ""));
    idx = setdiff(idx, chosen, 'stable');
    if ~isempty(idx) && numel(chosen) < MAXPOINTS
        chosen(end+1) = idx(1); %#ok<AGROW>
    end
end
chk{end+1} = sprintf('Chosen points (first match of each pattern in %s): %s', strjoin(PATTERNS, ' | '), strjoin(cellstr(scan.draw(chosen))', ' '));
for k = chosen
    chk{end+1} = sprintf('  point %s: path %s (error_flag %g, warning_flag %g, iter %g, conditional ran %g converged %g)', scan.draw(k), scan.path(k), ...
        scan.error_flag(k), scan.warning_flag(k), scan.iter(k), scan.conditional_ran(k), scan.conditional_converged(k)); %#ok<AGROW>
end
chk{end+1} = '';
fixtures = struct('label', {}, 'x', {}, 'path', {});
for k = chosen
    fixtures(end+1) = struct('label', char(scan.draw(k)), 'x', scan{k, 2:10}', 'path', char(scan.path(k))); %#ok<AGROW>
end

% (1) original routines, through the estimation command with a mode file at the point
base = fileread('nkm_pkf_smoother.mod');
assert(contains(base, 'mode_file=NKM_mh_mode_saved'));
for f = 1:numel(fixtures)
    lab = fixtures(f).label;
    xparam1 = fixtures(f).x; parameter_names = names'; hh = eye(9); fval = 0; %#ok<NASGU>
    save(sprintf('nkm_pt_%s.mat', lab), 'xparam1', 'hh', 'parameter_names', 'fval');
    fid = fopen(sprintf('nkm_branch_%s.mod', lab), 'w');
    fprintf(fid, '%s', strrep(base, 'mode_file=NKM_mh_mode_saved', sprintf('mode_file=nkm_pt_%s', lab)));
    fclose(fid);
    try
        t0 = tic;
        fixtures(f).orig = run_model(sprintf('nkm_branch_%s', lab));
        fixtures(f).t_orig = toc(t0);
    catch ME
        fixtures(f).orig = [];
        fixtures(f).err = ME.message;
        fixtures(f).via = 'direct';
    end
end
% (2) instrumented routines; (3) direct call
smoother_instrument(dynroot, workdir);
global SMTRACE
for f = 1:numel(fixtures)
    lab = fixtures(f).label;
    if ~isempty(fixtures(f).orig)
        SMTRACE = struct();
        fixtures(f).inst = run_model(sprintf('nkm_branch_%s', lab));
        fixtures(f).trace = SMTRACE;
    end
    [fixtures(f).direct, fixtures(f).dtrace, fixtures(f).dstored] = direct_call(fixtures(f).x, S);
    if ~isempty(fixtures(f).orig)
        fixtures(f).via = 'estimation';
        fixtures(f).res = fixtures(f).inst;
    else
        % the estimation command stops before the smoother (the likelihood at the point is infinite): direct call only
        fixtures(f).via = 'direct';
        fixtures(f).res = struct('M', S.M, 'oo', fixtures(f).direct, 'options', S.options);
        fixtures(f).trace = fixtures(f).dtrace;
        fixtures(f).t_orig = NaN;
    end
end
isest = cellfun(@(v) strcmp(v, 'estimation'), {fixtures.via});
via_est = strjoin({fixtures(isest).label}, ' ');
smoother_uninstrument(workdir);

% comparisons
chk{end+1} = 'Comparisons (bit identity, isequaln):';
n_compared = 0;
for f = 1:numel(fixtures)
    lab = fixtures(f).label;
    if isempty(fixtures(f).orig)
        chk{end+1} = sprintf('  point %s: the estimation command with a mode file at the point stops before the smoother (the likelihood at the point is not computable; message: %s). Fixtures from the direct call only.', lab, strtrim(strrep(fixtures(f).err, newline, ' '))); %#ok<AGROW>
        continue
    end
    [i1, d1] = compare_oo(fixtures(f).orig.oo, fixtures(f).res.oo);
    assert(i1, 'point %s: instrumented run differs from the original (max abs diff %g)', lab, d1);
    [i2, d2] = compare_oo(fixtures(f).res.oo, fixtures(f).direct);
    assert(i2, 'point %s: direct call differs from the estimation command (max abs diff %g)', lab, d2);
    n_compared = n_compared + 1;
    chk{end+1} = sprintf('  point %s: original vs instrumented estimation command: identical; estimation command vs direct call (occbin.DSGE_smoother + store_smoother_results): identical (smoothed, updated, filtered and k-step ahead variables, shocks, State_uncertainty, regime histories, flags)', lab); %#ok<AGROW>
end
assert(n_compared >= 1, 'no point where the estimation command reaches the smoother');
chk{end+1} = '';

% files
hdr = @(fid, what) fprintf(fid, '# %s Written by make_smoother_branch_fixtures.m; do not edit.\n# Dynare %s, MATLAB %s, %s, %s\n# Dynare files: %s\n# Points where the estimation command (mode file at the point) reaches the smoother: %s; the others (infinite likelihood at the point) come from a direct call of occbin.DSGE_smoother and store_smoother_results as dynare_estimation_1.m calls them.\n', what, dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')), stock_status, via_est);
% points
fid = fopen(fullfile(outdir, 'fixtures_smoother_branches_points.csv'), 'w');
hdr(fid, 'Parameter vectors (MATLAB order of the estimated parameters) of the points of fixtures_smoother_branches*.csv; the estimation command ran with a mode file holding the point, or (direct-call points, see the next line) the point was passed as xparam1.');
fprintf(fid, 'draw,name,value\n');
for f = 1:numel(fixtures)
    for i = 1:9, fprintf(fid, '%s,%s,%.17g\n', fixtures(f).label, names{i}, fixtures(f).x(i)); end
end
fclose(fid);
% fixtures
fid = fopen(fullfile(outdir, 'fixtures_smoother_branches.csv'), 'w');
hdr(fid, 'oo_ after the estimation command of nkm_pkf_smoother.mod with a mode file at each point (fixtures_smoother_branches_points.csv): levels, as stored in oo_. FilteredVariablesKStepAhead only for steps 1 and 8 (the command computes 1 to 8; the other steps are left out to keep the file small). A no_results row (name error_flag, value = oo_.occbin.smoother.error_flag) means oo_ holds no smoother results at that point.');
fprintf(fid, 'draw,field,name,step,period,name2,value\n');
for f = 1:numel(fixtures)
    oo = fixtures(f).res.oo; M = fixtures(f).res.M; opt = fixtures(f).res.options; lab = fixtures(f).label;
    if ~isfield(oo, 'SmoothedVariables')
        fprintf(fid, '%s,no_results,error_flag,0,0,,%d\n', lab, oo.occbin.smoother.error_flag);
        continue
    end
    for fl = {'SmoothedVariables', 'UpdatedVariables', 'FilteredVariables', 'SmoothedShocks'}
        nm = fieldnames(oo.(fl{1}));
        for i = 1:numel(nm)
            v = oo.(fl{1}).(nm{i});
            for t = 1:numel(v), fprintf(fid, '%s,%s,%s,0,%d,,%.17g\n', lab, fl{1}, nm{i}, t, v(t)); end
        end
    end
    K = oo.FilteredVariablesKStepAhead;
    for s = 1:size(K, 1)
        if ~ismember(opt.filter_step_ahead(s), [1 8]), continue, end   % steps 1 and 8 only (file size)
        for i = 1:size(K, 2)
            for t = 1:size(K, 3), fprintf(fid, '%s,FilteredVariablesKStepAhead,%s,%d,%d,,%.17g\n', lab, M.endo_names{i}, opt.filter_step_ahead(s), t, K(s, i, t)); end
        end
    end
    U = oo.Smoother.State_uncertainty;
    for t = 1:size(U, 3)
        for i = 1:size(U, 1), fprintf(fid, '%s,State_uncertainty,%s,0,%d,%s,%.17g\n', lab, M.endo_names{i}, t, M.endo_names{i}, U(i, i, t)); end
    end
end
fclose(fid);
% regimes and flags
fid = fopen(fullfile(outdir, 'fixtures_smoother_branches_regimes.csv'), 'w');
hdr(fid, 'Regime histories and flags of the OccBin smoother at each point.');
fprintf(fid, '# history: final = oo_.occbin.smoother.regime_history, realtime = realtime_regime_history, iter = a row of regime_history_iter (iteration = its row index).\n');
fprintf(fid, '# Scalar rows (history = flag name; value in the iteration column, period 0): error_flag, warning_flag (oo_.occbin.smoother); loop_counter (the variable iter of DSGE_smoother at the end: 1 = the while loop did not run), is_periodic, is_last_simulation_converged, realtime_successful, realtime_converged, conditional_ran, conditional_converged, fallback_ran, final_block, results_stored (0/1).\n');
fprintf(fid, 'draw,history,iteration,period,regime,regimestart\n');
for f = 1:numel(fixtures)
    lab = fixtures(f).label; sm = fixtures(f).res.oo.occbin.smoother; T = fixtures(f).trace;
    write_regime_rows(fid, lab, 'final', 1, sm.regime_history);
    write_regime_rows(fid, lab, 'realtime', 1, sm.realtime_regime_history);
    for it = 1:size(sm.regime_history_iter, 1), write_regime_rows(fid, lab, 'iter', it, sm.regime_history_iter(it, :)); end
    sc = {'error_flag', sm.error_flag(1); 'warning_flag', sm.warning_flag; 'loop_counter', T.loop_end.iter; 'is_periodic', T.loop_end.is_periodic; ...
          'is_last_simulation_converged', T.pre.is_last_simulation_converged; 'realtime_successful', T.pre.is_realtime_smoother_successful; ...
          'realtime_converged', T.pre.is_realtime_smoother_converged; 'conditional_ran', isfield(T, 'conditional_ran'); ...
          'conditional_converged', isfield(T, 'conditional_converged') && T.conditional_converged; 'fallback_ran', isfield(T, 'fallback_ran'); ...
          'final_block', isfield(T, 'final_block'); 'results_stored', isfield(fixtures(f).res.oo, 'SmoothedVariables')};
    for j = 1:size(sc, 1), fprintf(fid, '%s,%s,%d,0,,\n', lab, sc{j, 1}, sc{j, 2}); end
end
fclose(fid);
% trace
dr_names = S.M.endo_names(S.oo.dr.order_var);
exo_names = S.M.exo_names;
ft = fopen(fullfile(outdir, 'fixtures_smoother_branches_trace.csv'), 'w');
hdr(ft, 'Per-stage trace of the OccBin smoother at each point, from an instrumented copy of matlab/+occbin/DSGE_smoother.m.');
fprintf(ft, '# stage: realtime = first DsgeSmoother call with occbin_options (regimes from the occbin Kalman update); conditional = the conditional smoother call; iter<k> = DsgeSmoother call of iteration k of the while loop (k >= 2).\n');
fprintf(ft, '# quantity: alphahat = smoothed endogenous variables, alphahat0 = smoothed initial state (period 0), ahat = updated variables (realtime only), etahat = smoothed shocks.\n');
fprintf(ft, '# Endogenous quantities are deviations from the steady state in decision-rule order (M_.endo_names(oo_.dr.order_var)); shocks are named M_.exo_names. Stages that did not run have no rows.\n');
fprintf(ft, 'draw,stage,quantity,name,period,value\n');
fr = fopen(fullfile(outdir, 'fixtures_smoother_branches_trace_regimes.csv'), 'w');
hdr(fr, 'Regime histories going into (in) and coming out of (out) each stage of the OccBin smoother at each point (trace of fixtures_smoother_branches_trace.csv).');
fprintf(fr, '# stage realtime: out = history returned by the realtime DsgeSmoother call. solve1 = the occbin.solver and check_regimes step after it (iteration 1 of DSGE_smoother): in = realtime history, out = history after check_regimes. conditional: in = solve1 out, out = conditional smoother history. iter<k>: in/out as recorded around the call and the solver/check_regimes of iteration k.\n');
fprintf(fr, 'draw,stage,direction,period,regime,regimestart\n');
for f = 1:numel(fixtures)
    lab = fixtures(f).label; T = fixtures(f).trace;
    write_trace(ft, lab, 'realtime', T.realtime, dr_names, exo_names, true);
    write_regime_rows2(fr, lab, 'realtime', 'out', T.realtime.regime_history);
    write_regime_rows2(fr, lab, 'solve1', 'in', T.realtime.regime_history);
    write_regime_rows2(fr, lab, 'solve1', 'out', T.pre.regime_out);
    if isfield(T, 'conditional')
        write_trace(ft, lab, 'conditional', T.conditional, dr_names, exo_names, false);
        write_regime_rows2(fr, lab, 'conditional', 'in', T.pre.regime_out);
        write_regime_rows2(fr, lab, 'conditional', 'out', T.conditional.regime_history);
    end
    if isfield(T, 'iter')
        for k = 1:numel(T.iter)
            if ~isempty(T.iter(k).alphahat)
                st = sprintf('iter%d', k);
                write_trace(ft, lab, st, T.iter(k), dr_names, exo_names, false);
                write_regime_rows2(fr, lab, st, 'in', T.iter(k).regime_in);
                if isfield(T.iter(k), 'regime_out') && ~isempty(T.iter(k).regime_out)
                    write_regime_rows2(fr, lab, st, 'out', T.iter(k).regime_out);
                end
            end
        end
    end
end
fclose(ft); fclose(fr);
% per-point notes
for f = 1:numel(fixtures)
    sm = fixtures(f).res.oo.occbin.smoother; T = fixtures(f).trace;
    chk{end+1} = sprintf('point %s (%s): error_flag %d, warning_flag %d, loop counter iter %d, regime_history_iter rows %d, stored results %d, binding periods in final regime %d, in realtime regime %d, estimation command %.1f s', ...
        fixtures(f).label, fixtures(f).path, sm.error_flag(1), sm.warning_flag, T.loop_end.iter, size(sm.regime_history_iter, 1), isfield(fixtures(f).res.oo, 'SmoothedVariables'), ...
        numel(binding_periods(sm.regime_history)), numel(binding_periods(sm.realtime_regime_history)), fixtures(f).t_orig); %#ok<AGROW>
end
chk{end+1} = '';
chk{end+1} = sprintf('Computing time of make_smoother_branch_fixtures: %.0f s', toc(t_total));
fid = fopen(fullfile(outdir, 'smoother_branch_checks.txt'), 'w');
fprintf(fid, '%s\n', strjoin(chk, newline));
fclose(fid);
fprintf('%s\n', strjoin(chk, newline));
fprintf('make_smoother_branch_fixtures: done\n');

%% local functions
function r = run_model(name)
clear global M_ oo_ options_ estim_params_ bayestopt_ dataset_ dataset_info estimation_info
dynare(name, 'noclearall', 'nograph')
global M_ oo_ options_ estim_params_ bayestopt_
r.M = M_; r.oo = oo_; r.options = options_; r.estim_params = estim_params_; r.bayestopt = bayestopt_;
end

function S = prepare_state(S)
[S.dataset, S.dataset_info] = makedataset(S.options);
S.options = select_qz_criterium_value(S.options);
for f = {'Smoother', 'SmoothedVariables', 'UpdatedVariables', 'FilteredVariables', 'FilteredVariablesKStepAhead', 'SmoothedShocks', 'SmoothedMeasurementErrors'}
    if isfield(S.oo, f{1}), S.oo = rmfield(S.oo, f{1}); end
end
if isfield(S.oo, 'occbin')
    for f = {'smoother', 'linear_smoother'}
        if isfield(S.oo.occbin, f{1}), S.oo.occbin = rmfield(S.oo.occbin, f{1}); end
    end
end
S.gend = S.dataset.nobs;
end

function [oo, T, stored] = direct_call(x, S)
% as dynare_estimation_1.m / save_display_classical_smoother_results.m call the smoother
global SMTRACE
SMTRACE = struct();
M = set_all_parameters(x(:), S.estim_params, S.M);
oo = S.oo; bt = S.bayestopt;
[atT, innov, measurement_error, updated_variables, ys, trend_coeff, aK, ~, ~, P, PK, decomp, Trend, state_uncertainty, oo, bt.mf, a0T, state_uncertainty0] = ...
    occbin.DSGE_smoother(x(:), S.gend, transpose(S.dataset.data), S.dataset_info.missing.aindex, S.dataset_info.missing.state, M, oo, S.options, bt, S.estim_params, S.dataset, S.dataset_info);
stored = false;
if oo.occbin.smoother.error_flag(1) == 0
    oo = store_smoother_results(M, oo, S.options, bt, S.dataset, S.dataset_info, atT, innov, measurement_error, updated_variables, ys, trend_coeff, aK, P, PK, decomp, Trend, state_uncertainty, a0T, state_uncertainty0);
    stored = true;
end
T = SMTRACE;
end

function [ok, d] = compare_oo(a, b)
% the results of the smoother in two oo_ structures
ok = true; d = 0;
for f = {'SmoothedVariables', 'UpdatedVariables', 'FilteredVariables', 'FilteredVariablesKStepAhead', 'SmoothedShocks'}
    ok = ok && (isfield(a, f{1}) == isfield(b, f{1}));
    if isfield(a, f{1}) && isfield(b, f{1})
        ok = ok && isequaln(a.(f{1}), b.(f{1}));
        d = max(d, maxdiff(a.(f{1}), b.(f{1})));
    end
end
ok = ok && (isfield(a, 'Smoother') == isfield(b, 'Smoother'));
if isfield(a, 'Smoother') && isfield(b, 'Smoother') && isfield(a.Smoother, 'State_uncertainty')
    ok = ok && isequaln(a.Smoother.State_uncertainty, b.Smoother.State_uncertainty);
end
for f = {'regime_history', 'realtime_regime_history', 'regime_history_iter', 'error_flag', 'warning_flag'}
    ok = ok && isequaln(a.occbin.smoother.(f{1}), b.occbin.smoother.(f{1}));
end
end

function d = maxdiff(a, b)
if isstruct(a)
    d = 0;
    for f = fieldnames(a)'
        d = max(d, maxdiff(a.(f{1}), b.(f{1})));
    end
else
    d = max(abs(a(:) - b(:)));
end
end

function b = binding_periods(rh)
b = [];
for t = 1:numel(rh)
    if rh(t).regime(1) == 1 && rh(t).regimestart(1) == 1, b(end+1) = t; end %#ok<AGROW>
end
end

function write_regime_rows(fid, lab, history, iteration, rh)
for t = 1:numel(rh)
    fprintf(fid, '%s,%s,%d,%d,%s,%s\n', lab, history, iteration, t, sprintf('%d ', rh(t).regime(:)'), sprintf('%d ', rh(t).regimestart(:)'));
end
end

function write_regime_rows2(fid, lab, stage, direction, rh)
for t = 1:numel(rh)
    fprintf(fid, '%s,%s,%s,%d,%s,%s\n', lab, stage, direction, t, sprintf('%d ', rh(t).regime(:)'), sprintf('%d ', rh(t).regimestart(:)'));
end
end

function write_trace(fid, lab, stage, s, dr_names, exo_names, with_ahat)
put_rows(fid, lab, stage, 'alphahat', s.alphahat, dr_names, 1);
put_rows(fid, lab, stage, 'alphahat0', s.alphahat0, dr_names, 0);
if with_ahat, put_rows(fid, lab, stage, 'ahat', s.ahat, dr_names, 1); end
put_rows(fid, lab, stage, 'etahat', s.etahat, exo_names, 1);
end

function put_rows(fid, lab, stage, q, X, nm, p0)
for i = 1:size(X, 1)
    for t = 1:size(X, 2)
        fprintf(fid, '%s,%s,%s,%s,%d,%.17g\n', lab, stage, q, nm{i}, p0 + t - 1, X(i, t));
    end
end
end
