function info = smoother_fixture_set(cfg)
% Writes the OccBin smoother fixtures of one model at one point (see the README of the folder).
% Uses MATLAB Dynare 7.2 routines only. Called by make_smoother_fixtures.m of ../occbin_pkf_me and
% ../occbin_pkf_missing; runs from a temporary folder (run_matlab.sh).
%
% cfg fields:
%   mod        smoother model (no extension), with mode_file=<modefile>, in the current folder
%   modefile   its mode file (no extension), in the current folder
%   mod_variant  true: make a variant of the mod and of the mode file for the point cfg.x (scan points)
%   label      name of the point; x: the point (column, MATLAB's order); names: parameter names
%   prefix     output file prefix (files <prefix>.csv, _regimes, _trace, _trace_regimes, _point)
%   outdir, steps (k-step ahead steps written), S (state from smoother_lib prepare_state), what (text)
%   stock_status  (optional) the text returned by use_stock_dynare72, written into each header
% Per point: the estimation command with a mode file at the point (original routines), the same with
% an instrumented +occbin/DSGE_smoother.m, and a direct call as dynare_estimation_1 does; the three are
% asserted bit-identical when the estimation command reaches the smoother (otherwise the direct call
% is the source, and the header says so).
L = @(varargin) smoother_lib(varargin{:});
dynroot = fileparts(which('dynare'));
workdir = pwd;
S = cfg.S;
slim = isfield(cfg, 'slim') && cfg.slim;   % scan-point sets: fewer fields (size)
lab = cfg.label;
modname = cfg.mod;
if isfield(cfg, 'mod_variant') && cfg.mod_variant
    tag = ['pt_' regexprep(lab, '\W', '_')];
    xparam1 = cfg.x(:); parameter_names = cfg.names(:); hh = eye(numel(xparam1)); fval = 0; %#ok<NASGU>
    save([tag '.mat'], 'xparam1', 'hh', 'parameter_names', 'fval');
    base = fileread([cfg.mod '.mod']);
    assert(contains(base, ['mode_file=' cfg.modefile]));
    modname = ['variant_' tag];
    fid = fopen([modname '.mod'], 'w'); fprintf(fid, '%s', strrep(base, ['mode_file=' cfg.modefile], ['mode_file=' tag])); fclose(fid);
end
% (1) original routines
smoother_uninstrument(workdir);
via = 'estimation'; err = '';
try
    t0 = tic; orig = L('run_model', modname); t_est = toc(t0);
catch ME
    orig = []; via = 'direct'; err = strtrim(strrep(ME.message, newline, ' ')); t_est = NaN;
end
% (2) instrumented routines and (3) direct call
smoother_instrument(dynroot, workdir);
global SMTRACE
if ~isempty(orig)
    SMTRACE = struct();
    inst = L('run_model', modname);
    trace = SMTRACE;
end
[direct, dtrace, ~] = L('direct_call', cfg.x, S);
smoother_uninstrument(workdir);
cmp = '';
if ~isempty(orig)
    [i1, d1] = L('compare_oo', orig.oo, inst.oo);
    assert(i1, 'point %s: instrumented run differs from the original (max abs diff %g)', lab, d1);
    [i2, d2] = L('compare_oo', inst.oo, direct);
    assert(i2, 'point %s: direct call differs from the estimation command (max abs diff %g)', lab, d2);
    cmp = 'original routines, instrumented routines and direct call are bit-identical (isequaln)';
    res = inst;
else
    trace = dtrace;
    res = struct('M', S.M, 'oo', direct, 'options', S.options);
    cmp = ['the estimation command stops before the smoother (' err '); fixtures from the direct call'];
end
oo = res.oo; M = res.M; opt = res.options; T = trace; sm = oo.occbin.smoother;
nobs = opt.nobs;
stamp = sprintf('# Dynare %s, MATLAB %s, %s, %s', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
if isfield(cfg, 'stock_status')   % the status text of ../_common/use_stock_dynare72.m, set by the driver
    stamp = sprintf('%s\n# Dynare files: %s', stamp, cfg.stock_status);
end
nm = cfg.names(:)';
% ---- point
fid = fopen(fullfile(cfg.outdir, [cfg.prefix '_point.csv']), 'w');
fprintf(fid, '# Parameter vector (MATLAB order of the estimated parameters) of %s, point %s. Written by make_smoother_fixtures.m; do not edit.\n%s\nname,value\n', cfg.what, lab, stamp);
for i = 1:numel(nm), fprintf(fid, '%s,%.17g\n', nm{i}, cfg.x(i)); end
fclose(fid);
% ---- main fixtures
stored = isfield(oo, 'SmoothedVariables');
fid = fopen(fullfile(cfg.outdir, [cfg.prefix '.csv']), 'w');
fprintf(fid, '# OccBin smoother (PKF) of %s at point %s: oo_ as stored by the estimation command (levels), see README.md. Written by make_smoother_fixtures.m; do not edit.\n%s\n', cfg.what, lab, stamp);
if slim
    fprintf(fid, '# Reduced set (scan point): SmoothedVariables, UpdatedVariables, SmoothedShocks, SmoothedMeasurementErrors and the State_uncertainty diagonal only; the mode-point sets of this folder also have FilteredVariables, FilteredVariablesKStepAhead, Init_State and the linear smoother. Source: %s.\n', cmp);
else
    fprintf(fid, '# FilteredVariablesKStepAhead for steps %s only (the command computes 1 to %d); State_uncertainty: diagonal only; linear_* = oo_.occbin.linear_smoother (SmoothedVariables and SmoothedShocks only). Source: %s.\n', ...
        strjoin(string(cfg.steps), ' and '), max(opt.filter_step_ahead), cmp);
end
fprintf(fid, 'field,name,step,period,name2,value\n');
if ~stored
    fprintf(fid, 'no_results,error_flag,0,0,,%d\n', sm.error_flag(1));
else
    for fl = iff(slim, {'SmoothedVariables', 'UpdatedVariables', 'SmoothedShocks', 'SmoothedMeasurementErrors'}, {'SmoothedVariables', 'UpdatedVariables', 'FilteredVariables', 'SmoothedShocks', 'SmoothedMeasurementErrors'})
        if ~isfield(oo, fl{1}), continue, end
        names = fieldnames(oo.(fl{1}));
        for i = 1:numel(names)
            v = oo.(fl{1}).(names{i});
            if all(isnan(v)), continue, end
            for t = 1:numel(v), fprintf(fid, '%s,%s,0,%d,,%.17g\n', fl{1}, names{i}, t, v(t)); end
        end
    end
    K = oo.FilteredVariablesKStepAhead;
    for s = 1:size(K, 1)
        if slim || ~ismember(opt.filter_step_ahead(s), cfg.steps), continue, end
        for i = 1:size(K, 2)
            for t = 1:size(K, 3), fprintf(fid, 'FilteredVariablesKStepAhead,%s,%d,%d,,%.17g\n', M.endo_names{i}, opt.filter_step_ahead(s), t, K(s, i, t)); end
        end
    end
    U = oo.Smoother.State_uncertainty;
    for t = 1:size(U, 3)
        for i = 1:size(U, 1), fprintf(fid, 'State_uncertainty,%s,0,%d,%s,%.17g\n', M.endo_names{i}, t, M.endo_names{i}, U(i, i, t)); end
    end
    names = fieldnames(oo.Smoother.Init_State);
    if slim, names = {}; end
    for i = 1:numel(names), fprintf(fid, 'Init_State,%s,0,0,,%.17g\n', names{i}, oo.Smoother.Init_State.(names{i})(1)); end
    ls = oo.occbin.linear_smoother;
    for fl = iff(slim, {}, {'SmoothedVariables', 'SmoothedShocks'})
        names = fieldnames(ls.(fl{1}));
        for i = 1:numel(names)
            v = ls.(fl{1}).(names{i});
            for t = 1:numel(v), fprintf(fid, 'linear_%s,%s,0,%d,,%.17g\n', fl{1}, names{i}, t, v(t)); end
        end
    end
end
fclose(fid);
% ---- regimes and flags
fid = fopen(fullfile(cfg.outdir, [cfg.prefix '_regimes.csv']), 'w');
fprintf(fid, '# Regime histories and flags of the OccBin smoother of %s at point %s. Written by make_smoother_fixtures.m; do not edit.\n%s\n', cfg.what, lab, stamp);
fprintf(fid, '# run = the point. history: final = oo_.occbin.smoother.regime_history, realtime = realtime_regime_history, iter = a row of regime_history_iter (iteration = its row index).\n');
fprintf(fid, '# Scalar rows (history = flag name; value in the iteration column, period 0): error_flag, warning_flag (oo_.occbin.smoother); loop_counter (the variable iter of DSGE_smoother at the end: 1 = the while loop did not run), is_periodic, is_last_simulation_converged, realtime_successful, realtime_converged, conditional_ran, conditional_converged, fallback_ran, final_block, results_stored (0/1).\n');
fprintf(fid, 'run,history,iteration,period,regime,regimestart\n');
L('write_regime_rows', fid, lab, 'final', 1, sm.regime_history);
L('write_regime_rows', fid, lab, 'realtime', 1, sm.realtime_regime_history);
for it = 1:size(sm.regime_history_iter, 1), L('write_regime_rows', fid, lab, 'iter', it, sm.regime_history_iter(it, :)); end
flags = {'error_flag', sm.error_flag(1); 'warning_flag', sm.warning_flag; 'loop_counter', T.loop_end.iter; 'is_periodic', T.loop_end.is_periodic; ...
    'is_last_simulation_converged', T.pre.is_last_simulation_converged; 'realtime_successful', T.pre.is_realtime_smoother_successful; ...
    'realtime_converged', T.pre.is_realtime_smoother_converged; 'conditional_ran', isfield(T, 'conditional_ran'); ...
    'conditional_converged', isfield(T, 'conditional_converged') && T.conditional_converged; 'fallback_ran', isfield(T, 'fallback_ran'); ...
    'final_block', isfield(T, 'final_block'); 'results_stored', stored};
for j = 1:size(flags, 1), fprintf(fid, '%s,%s,%d,0,,\n', lab, flags{j, 1}, flags{j, 2}); end
fclose(fid);
% ---- trace
dr_names = S.M.endo_names(S.oo.dr.order_var);
exo_names = S.M.exo_names;
obs_names = S.options.varobs(:)';
ft = fopen(fullfile(cfg.outdir, [cfg.prefix '_trace.csv']), 'w');
fprintf(ft, '# Per-stage trace of the OccBin smoother of %s at point %s, from an instrumented copy of matlab/+occbin/DSGE_smoother.m. Written by make_smoother_fixtures.m; do not edit.\n%s\n', cfg.what, lab, stamp);
fprintf(ft, '# stage: realtime = first DsgeSmoother call with occbin_options; conditional = the conditional smoother call; iter<k> = DsgeSmoother call of iteration k of the while loop (k >= 2). Stages that did not run have no rows.\n');
fprintf(ft, '# quantity: alphahat = smoothed endogenous variables, alphahat0 = smoothed initial state (period 0), ahat = updated variables (realtime only), etahat = smoothed shocks, epsilonhat = smoothed measurement errors (varobs order).\n');
fprintf(ft, '# Endogenous quantities are deviations from the steady state in decision-rule order (M_.endo_names(oo_.dr.order_var)).\n');
if slim, fprintf(ft, '# Reduced set (scan point): only alphahat0, etahat and epsilonhat per stage (the mode-point sets of this folder also have alphahat and ahat).\n'); end
fprintf(ft, 'stage,quantity,name,period,value\n');
fr = fopen(fullfile(cfg.outdir, [cfg.prefix '_trace_regimes.csv']), 'w');
fprintf(fr, '# Regime histories going into (in) and coming out of (out) each stage of the OccBin smoother of %s at point %s. Written by make_smoother_fixtures.m; do not edit.\n%s\n', cfg.what, lab, stamp);
fprintf(fr, '# realtime: out = history returned by the realtime DsgeSmoother call. solve1 = the occbin.solver and check_regimes step after it: in = realtime history, out = history after check_regimes. conditional: in = solve1 out, out = conditional smoother history. iter<k>: in/out around the call and the solver/check_regimes of iteration k.\n');
fprintf(fr, 'stage,direction,period,regime,regimestart\n');
L('write_trace', ft, 'realtime', T.realtime, dr_names, exo_names, obs_names, true, slim);
L('write_regime_rows2', fr, 'realtime', 'out', T.realtime.regime_history);
L('write_regime_rows2', fr, 'solve1', 'in', T.realtime.regime_history);
L('write_regime_rows2', fr, 'solve1', 'out', T.pre.regime_out);
if isfield(T, 'conditional')
    L('write_trace', ft, 'conditional', T.conditional, dr_names, exo_names, obs_names, false, slim);
    L('write_regime_rows2', fr, 'conditional', 'in', T.pre.regime_out);
    L('write_regime_rows2', fr, 'conditional', 'out', T.conditional.regime_history);
end
if isfield(T, 'iter')
    for k = 1:numel(T.iter)
        if ~isempty(T.iter(k).alphahat)
            st = sprintf('iter%d', k);
            L('write_trace', ft, st, T.iter(k), dr_names, exo_names, obs_names, false, slim);
            L('write_regime_rows2', fr, st, 'in', T.iter(k).regime_in);
            if isfield(T.iter(k), 'regime_out') && ~isempty(T.iter(k).regime_out)
                L('write_regime_rows2', fr, st, 'out', T.iter(k).regime_out);
            end
        end
    end
end
fclose(ft); fclose(fr);
% ---- info returned
info = struct('label', lab, 'via', via, 'comparison', cmp, 'error_flag', sm.error_flag(1), 'warning_flag', sm.warning_flag, ...
    'loop_counter', T.loop_end.iter, 'is_periodic', T.loop_end.is_periodic, 'conditional_ran', isfield(T, 'conditional_ran'), ...
    'conditional_converged', isfield(T, 'conditional_converged') && T.conditional_converged, 'fallback_ran', isfield(T, 'fallback_ran'), ...
    'realtime_successful', T.pre.is_realtime_smoother_successful, 'realtime_converged', T.pre.is_realtime_smoother_converged, ...
    'results_stored', stored, 'n_binding_final', numel(L('binding_periods', sm.regime_history)), 'n_binding_realtime', numel(L('binding_periods', sm.realtime_regime_history)), ...
    'iter_rows', size(sm.regime_history_iter, 1), 'seconds_estimation', t_est);
info.line = sprintf('point %s: via %s; error_flag %d, warning_flag %d, loop_counter %d, is_periodic %d, conditional ran %d converged %d, fallback %d, realtime successful %d converged %d, stored %d, binding periods final %d realtime %d, regime_history_iter rows %d; %s', ...
    lab, via, info.error_flag, info.warning_flag, info.loop_counter, info.is_periodic, info.conditional_ran, info.conditional_converged, info.fallback_ran, ...
    info.realtime_successful, info.realtime_converged, stored, info.n_binding_final, info.n_binding_realtime, info.iter_rows, cmp);
end

function r = iff(c, a, b)
if c, r = a; else, r = b; end
end
