% Scans parameter points for the branches of MATLAB Dynare 7.2's OccBin smoother (+occbin/DSGE_smoother.m)
% that the mode-file point doesn't reach: the iteration loop, the conditional smoother, periodic
% regimes, the realtime fallback, and the error flags (see README.md, "Smoother branches").
% Writes smoother_branch_scan.csv (one row per point) and smoother_branch_scan.txt (summary).
% Run it through run_matlab.sh scan_smoother_branches. Uses MATLAB Dynare 7.2 routines only.
%
% The points are the 200 prior draws of pkf_branch_scan.csv (made by scan_pkf_branches.m), the mode-file
% point and the prior mean. SCAN_EXTRA=<n> adds n more draws from the same seeded generator (draws 201...).
% At each point the smoother is called as dynare_estimation_1.m / save_display_classical_smoother_results.m
% call it (occbin.DSGE_smoother with the point as xparam1, then store_smoother_results when error_flag is 0),
% from the state of a run of nkm_pkf_smoother.mod, with an instrumented copy of +occbin/DSGE_smoother.m
% (smoother_instrument.m) that records which branches ran. Everything is guarded by try/catch.

% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m: the .orig-72 copies of the locally patched files of the install,
% PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"); the status text goes into the header of each fixture.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
outdir = getenv('OUT_DIR');
workdir = pwd;
dynroot = fileparts(which('dynare'));
t_total = tic;
modname = getenv('SCAN_MOD');                 % default: nkm_pkf_smoother (SCAN_MOD=nkm_pkf_me_smoother in ../occbin_pkf_me)
if isempty(modname), modname = 'nkm_pkf_smoother'; end
S = run_model(modname);                       % original Dynare routines
S = prepare_state(S);
names = S.bayestopt.name(:)';
smoother_instrument(dynroot, workdir);

% points
scan = readtable('pkf_branch_scan.csv', 'CommentStyle', '#');
assert(isequal(scan.Properties.VariableNames(2:10), names), 'parameter order differs from pkf_branch_scan.csv');
labels = arrayfun(@(d) sprintf('%d', d), scan.draw', 'UniformOutput', false);
X = scan{:, 2:10}';
modept = readtable('nkm_mode_file_point.csv', 'TextType', 'string');
assert(isequal(cellstr(modept.name)', names));
extra = str2double(getenv('SCAN_EXTRA'));
if isnan(extra), extra = 0; end
if extra > 0
    rng(20261219, 'twister');
    prior_draw(S.bayestopt, S.options.prior_trunc);
    G = zeros(9, 200 + extra);
    for d = 1:200 + extra
        x = prior_draw(); G(:, d) = x(:);
    end
    assert(max(abs(G(:, 1:200) - X), [], 'all') < 1e-12 * max(abs(X), [], 'all'), 'regenerated draws differ from pkf_branch_scan.csv');
    X = [X G(:, 201:end)];
    labels = [labels arrayfun(@(d) sprintf('%d', d), 201:200 + extra, 'UniformOutput', false)];
end
X = [X modept.value S.bayestopt.p1(:)];
labels = [labels {'mode_file_point', 'prior_mean'}];
n = size(X, 2);

cols = {'path', 'exception', 'error_flag', 'warning_flag', 'realtime_successful', 'realtime_converged', 'conditional_ran', ...
        'conditional_converged', 'iter', 'is_periodic', 'is_last_simulation_converged', 'fallback_ran', 'n_binding_final', ...
        'n_binding_realtime', 'final_block', 'results_stored', 'n_history_iter_rows', 'seconds'};
rows = cell(n, 1);
fid = fopen(fullfile(outdir, 'smoother_branch_scan.csv'), 'w');
fprintf(fid, '# Branches of MATLAB Dynare 7.2''s OccBin smoother (occbin.DSGE_smoother) at the points of pkf_branch_scan.csv, the mode-file point and the prior mean (%s.mod). Written by scan_smoother_branches.m; do not edit.\n', modname);
fprintf(fid, '# Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
fprintf(fid, '# Dynare files: %s\n', stock_status);
fprintf(fid, '# Flags are 0/1 (empty after an exception). seconds = wall time of the smoother call (the scan ran with other work on the machine only if noted in the README).\n');
fprintf(fid, 'draw,%s,%s\n', strjoin(names, ','), strjoin(cols, ','));
for k = 1:n
    r = call_smoother(X(:, k), S);
    rows{k} = r;
    fprintf(fid, '%s,%s,%s\n', labels{k}, strjoin(arrayfun(@(v) sprintf('%.17g', v), X(:, k)', 'UniformOutput', false), ','), ...
            strjoin(cellfun(@(c) fmt(r.(c)), cols, 'UniformOutput', false), ','));
    if mod(k, 20) == 0, fprintf('scan: %d of %d points, %.0f s\n', k, n, toc(t_total)); end
end
fclose(fid);

% summary
paths = cellfun(@(r) r.path, rows, 'UniformOutput', false);
up = unique(paths);
L = {};
L{end+1} = '# Summary of smoother_branch_scan.csv. Written by scan_smoother_branches.m; do not edit.';
L{end+1} = sprintf('# Dynare %s, MATLAB %s, %s, %s', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
L{end+1} = sprintf('# Dynare files: %s', stock_status);
L{end+1} = sprintf('%d points: %d prior draws of pkf_branch_scan.csv%s, the mode-file point and the prior mean.', n, 200, iff(extra > 0, sprintf(' and %d more from the same generator', extra), ''));
L{end+1} = '';
L{end+1} = 'Paths (a point has exactly one path; see make_path in this script):';
for i = 1:numel(up)
    idx = find(strcmp(paths, up{i}));
    L{end+1} = sprintf('  %-34s %4d points; first: %s', up{i}, numel(idx), strjoin(labels(idx(1:min(8, numel(idx)))), ' '));
end
L{end+1} = '';
L{end+1} = 'Branch counts:';
flags = {'realtime_successful', 'realtime_converged', 'conditional_ran', 'conditional_converged', 'is_periodic', 'is_last_simulation_converged', 'fallback_ran', 'final_block', 'results_stored'};
for i = 1:numel(flags)
    v = cellfun(@(r) double(r.(flags{i})), rows);
    L{end+1} = sprintf('  %-30s true at %d points, false at %d, exception at %d', flags{i}, sum(v == 1), sum(v == 0), sum(isnan(v)));
end
it = cellfun(@(r) double(r.iter), rows);
for v = unique(it(~isnan(it)))'
    L{end+1} = sprintf('  iter == %-3d                     %d points', v, sum(it == v));
end
ef = cellfun(@(r) double(r.error_flag), rows); wf = cellfun(@(r) double(r.warning_flag), rows);
for v = unique(ef(~isnan(ef)))', L{end+1} = sprintf('  error_flag == %-4d             %d points', v, sum(ef == v)); end
for v = unique(wf(~isnan(wf)))', L{end+1} = sprintf('  warning_flag == %-4d           %d points', v, sum(wf == v)); end
ex = find(cellfun(@(r) ~isempty(r.exception), rows));
L{end+1} = sprintf('  exceptions                     %d points', numel(ex));
for k = ex(:)'
    L{end+1} = sprintf('    point %s: %s', labels{k}, rows{k}.exception);
end
sec = cellfun(@(r) double(r.seconds), rows);
L{end+1} = '';
L{end+1} = sprintf('Seconds per smoother call: median %.2f, max %.2f (point %s); total scan time %.0f s.', median(sec), max(sec), labels{find(sec == max(sec), 1)}, toc(t_total));
fid = fopen(fullfile(outdir, 'smoother_branch_scan.txt'), 'w');
fprintf(fid, '%s\n', strjoin(L, newline));
fclose(fid);
fprintf('%s\n', strjoin(L, newline));
fprintf('scan_smoother_branches: done\n');

%% local functions
function s = iff(c, a, b)
if c, s = a; else, s = b; end
end

function t = fmt(v)
if ischar(v) || isstring(v)
    t = ['"' strrep(char(v), '"', '''') '"'];
elseif isnan(v)
    t = '';
else
    t = sprintf('%.17g', v);
end
end

function r = run_model(name)
% Runs a .mod file from a clean state (noclearall keeps oo_ and M_ of the previous run otherwise).
clear global M_ oo_ options_ estim_params_ bayestopt_ dataset_ dataset_info estimation_info
dynare(name, 'noclearall', 'nograph')
global M_ oo_ options_ estim_params_ bayestopt_
r.M = M_; r.oo = oo_; r.options = options_; r.estim_params = estim_params_; r.bayestopt = bayestopt_;
end

function S = prepare_state(S)
% State of the direct smoother calls: the objects after a run of the estimation command, without the
% smoother results, as at the point where dynare_estimation_1 calls the smoother.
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
S.options.occbin.smoother.plot = false;      % no figures; does not change results
S.options.occbin.smoother.waitbar = false;
S.gend = S.dataset.nobs;
end

function r = call_smoother(x, S)
global SMTRACE
SMTRACE = struct();
r = struct('path', '', 'exception', '', 'error_flag', NaN, 'warning_flag', NaN, 'realtime_successful', NaN, 'realtime_converged', NaN, ...
           'conditional_ran', NaN, 'conditional_converged', NaN, 'iter', NaN, 'is_periodic', NaN, 'is_last_simulation_converged', NaN, ...
           'fallback_ran', NaN, 'n_binding_final', NaN, 'n_binding_realtime', NaN, 'final_block', NaN, 'results_stored', NaN, ...
           'n_history_iter_rows', NaN, 'seconds', NaN);
t0 = tic;
try
    M = set_all_parameters(x(:), S.estim_params, S.M);
    oo = S.oo; bt = S.bayestopt;
    [atT, innov, measurement_error, updated_variables, ys, trend_coeff, aK, ~, ~, P, PK, decomp, Trend, state_uncertainty, oo, bt.mf, a0T, state_uncertainty0] = ...
        occbin.DSGE_smoother(x(:), S.gend, transpose(S.dataset.data), S.dataset_info.missing.aindex, S.dataset_info.missing.state, M, oo, S.options, bt, S.estim_params, S.dataset, S.dataset_info);
    stored = false;
    if oo.occbin.smoother.error_flag(1) == 0
        oo = store_smoother_results(M, oo, S.options, bt, S.dataset, S.dataset_info, atT, innov, measurement_error, updated_variables, ys, trend_coeff, aK, P, PK, decomp, Trend, state_uncertainty, a0T, state_uncertainty0);
        stored = true;
    end
    sm = oo.occbin.smoother;
    T = SMTRACE;
    r.error_flag = sm.error_flag(1);
    r.warning_flag = sm.warning_flag;
    r.realtime_successful = T.pre.is_realtime_smoother_successful;
    r.realtime_converged = T.pre.is_realtime_smoother_converged;
    r.conditional_ran = isfield(T, 'conditional_ran');
    r.conditional_converged = isfield(T, 'conditional_converged') && T.conditional_converged;
    r.iter = T.loop_end.iter;
    r.is_periodic = T.loop_end.is_periodic;
    r.is_last_simulation_converged = T.pre.is_last_simulation_converged;
    r.fallback_ran = isfield(T, 'fallback_ran');
    r.final_block = isfield(T, 'final_block');
    r.results_stored = stored;
    r.n_binding_final = numel(binding_periods(sm.regime_history));
    r.n_binding_realtime = numel(binding_periods(sm.realtime_regime_history));
    r.n_history_iter_rows = size(sm.regime_history_iter, 1);
    r.path = make_path(r, T);
catch ME
    r.exception = strtrim(strrep(strrep(ME.message, newline, ' '), ',', ';'));
    r.path = 'exception';
end
r.seconds = toc(t0);
end

function p = make_path(r, T)
% The path through DSGE_smoother, from the flags (exactly one label per point).
if r.error_flag ~= 0
    p = sprintf('error_flag_%d', r.error_flag);
    if ~r.realtime_successful, p = [p '_realtime_failed']; end
    return
end
if r.warning_flag == 322
    p = 'warning_322_realtime_fallback';
elseif r.warning_flag == 321
    p = 'warning_321_periodic';
elseif r.warning_flag == 320
    p = 'warning_320_other_regime';
elseif r.warning_flag ~= 0
    p = sprintf('warning_%d', r.warning_flag);
elseif r.conditional_ran && r.conditional_converged
    p = 'conditional_converged';
elseif r.iter > 1
    p = sprintf('loop_converged_iter_%d', r.iter);
else
    p = 'realtime_converged_no_loop';
end
if ~r.realtime_successful, p = [p '_realtime_failed']; end
if r.conditional_ran && ~r.conditional_converged && ~startsWith(p, 'conditional'), p = [p '_cond_ran']; end
end

function b = binding_periods(rh)
b = [];
for t = 1:numel(rh)
    if rh(t).regime(1) == 1 && rh(t).regimestart(1) == 1, b(end+1) = t; end %#ok<AGROW>
end
end
