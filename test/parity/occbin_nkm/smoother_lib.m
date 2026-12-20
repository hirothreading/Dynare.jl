function varargout = smoother_lib(fn, varargin)
% Helpers shared by the OccBin smoother fixture scripts (smoother_fixture_set.m and the drivers of
% ../occbin_pkf_me and ../occbin_pkf_missing). Call as smoother_lib('name', args...).
f = str2func(fn);
[varargout{1:nargout}] = f(varargin{:});
end

function r = run_model(name)
% Runs a .mod file from a clean state (dynare's noclearall keeps oo_ and M_ of the previous run otherwise).
clear global M_ oo_ options_ estim_params_ bayestopt_ dataset_ dataset_info estimation_info
dynare(name, 'noclearall', 'nograph')
global M_ oo_ options_ estim_params_ bayestopt_
r.M = M_; r.oo = oo_; r.options = options_; r.estim_params = estim_params_; r.bayestopt = bayestopt_;
end

function S = prepare_state(S)
% State of the direct smoother calls: the objects after a run of the estimation command, without the smoother
% results, as at the point where dynare_estimation_1 calls the smoother.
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
for f = {'SmoothedVariables', 'UpdatedVariables', 'FilteredVariables', 'FilteredVariablesKStepAhead', 'SmoothedShocks', 'SmoothedMeasurementErrors'}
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

function write_regime_rows2(fid, stage, direction, rh)
for t = 1:numel(rh)
    fprintf(fid, '%s,%s,%d,%s,%s\n', stage, direction, t, sprintf('%d ', rh(t).regime(:)'), sprintf('%d ', rh(t).regimestart(:)'));
end
end

function put_rows(fid, stage, q, X, nm, p0)
for i = 1:size(X, 1)
    for t = 1:size(X, 2)
        fprintf(fid, '%s,%s,%s,%d,%.17g\n', stage, q, nm{i}, p0 + t - 1, X(i, t));
    end
end
end

function write_trace(fid, stage, s, dr_names, exo_names, obs_names, with_ahat, slim)
% slim = true: only alphahat0, etahat and epsilonhat (size)
if nargin < 8, slim = false; end
if ~slim, put_rows(fid, stage, 'alphahat', s.alphahat, dr_names, 1); end
put_rows(fid, stage, 'alphahat0', s.alphahat0, dr_names, 0);
if with_ahat && ~slim, put_rows(fid, stage, 'ahat', s.ahat, dr_names, 1); end
put_rows(fid, stage, 'etahat', s.etahat, exo_names, 1);
if isfield(s, 'epsilonhat'), put_rows(fid, stage, 'epsilonhat', s.epsilonhat, obs_names, 1); end
end
