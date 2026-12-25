% Fixtures of test/parity/lik_init45 (README.md, "calib_smoother"): calib_smoother after estimation(lik_init = 4 or 5), whose value
% stays in options_. Run it through run_matlab_calib.sh; it runs unchanged on arm64 and x86_64. Stock MATLAB Dynare 7.2
% (../_common/use_stock_dynare72.m); no expected value is typed in here. ONLY: some cases (names separated by commas).
%
% kalman_steady_state (lik_init = 4): the mex file of the macOS arm64 package can't be loaded; the row mex,loads says whether
% it does here. Cases 'mex' run Dynare as installed. Cases 'substitute' put a kalman_steady_state.m in the current folder that
% iterates the variance recursion of the Kalman filter to its fixed point (write_substitute): NOT Dynare's solver, but everything
% else is stock Dynare (as in make_fixtures.m).
%
% Output (OUT_DIR): fixtures_calib_info.csv   case,quantity,text ; fixtures_calib_values.csv   ragged rows, no header:
%   case,object,values (%.17g). Quantities and objects: README.md.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
addpath(pwd);
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR is not set');
global M_ options_ oo_ estim_params_ bayestopt_
fi = fopen(fullfile(outdir, 'fixtures_calib_info.csv'), 'w');
fv = fopen(fullfile(outdir, 'fixtures_calib_values.csv'), 'w');
fx('header', fi, 'calib_smoother after estimation(lik_init = 4 or 5) (README.md): case,quantity,text.', 'make_fixtures_calib.m', stock_status);
fx('header', fv, 'calib_smoother after estimation(lik_init = 4 or 5) (README.md), ragged rows without header: case,object,values.', 'make_fixtures_calib.m', stock_status);
fprintf(fi, 'case,quantity,text\n');
loads = 1; msg = '';
try
    P_ = kalman_steady_state(0.5, 1, 1); %#ok<NASGU>   (the mex file wants one output argument)
catch e
    loads = 0; msg = clean(e.message);
end
fprintf(fi, 'mex,loads,"%d"\nmex,message,"%s"\n', loads, msg);
fprintf('CASE mex: loads %d %s\n', loads, msg);

cases = read_cases('cases_calib.txt');
if ~isempty(getenv('ONLY')), cases = cases(ismember(cellfun(@(c) c{1}, cases(:, 1), 'UniformOutput', false), strsplit(getenv('ONLY'), ',')), :); end
swvars = {'y', 'c', 'inve', 'kp', 'pinf', 'r', 'w', 'lab', 'a', 'b', 'g', 'dy', 'labobs'};
for ic = 1:size(cases, 1)
    [name, kind] = deal(cases{ic, 1}{:});
    write_mod(['k_' name], cases{ic, 2});
    clear_globals();
    substitute(strcmp(kind, 'substitute'));
    global M_ options_ oo_ estim_params_ bayestopt_ %#ok<REDEFGL>
    [status, msg, stopped_in] = run_dynare(['k_' name]);
    fprintf(fi, '%s,kind,"%s"\n%s,status,"%s"\n%s,message,"%s"\n%s,stopped_in,"%s"\n', name, kind, name, status, name, clean(msg), name, stopped_in);
    fprintf('CASE %s: %s %s %s\n', name, status, clean(msg), stopped_in);
    if ~strcmp(status, 'ok'), continue, end
    fprintf(fi, '%s,lik_init,"%d"\n', name, options_.lik_init);
    % the smoother of the estimation command and that of calib_smoother, with the same sample
    E = evalin('base', 'l45_estimation');
    if endsWith(name, '_same')
        gap = 0;
        for v = fieldnames(E.SmoothedVariables)', gap = max(gap, max(abs(E.SmoothedVariables.(v{1})(:) - oo_.SmoothedVariables.(v{1})(:)))); end
        fprintf(fi, '%s,gap_with_estimation,"%.3g"\n', name, gap);
        fprintf('SAME %s: largest difference between the smoothers of estimation and calib_smoother %.3g\n', name, gap);
    end
    if contains(name, 'decomposition')
        S = oo_.shock_decomposition;     % variable x (shocks, initial values, smoothed) x period
        for i = 1:M_.endo_nbr, for j = 1:size(S, 2), fx('row', fv, sprintf('%s,shock_decomposition%d:%s', name, j, M_.endo_names{i}), S(i, j, :)); end, end
        continue
    end
    for o = {'SmoothedVariables', 'UpdatedVariables', 'SmoothedShocks', 'SmoothedMeasurementErrors'}
        if ~isfield(oo_, o{1}), continue, end
        f = fieldnames(oo_.(o{1}));
        if startsWith(name, 'sw') && ~strcmp(o{1}, 'SmoothedShocks'), f = intersect(f, swvars); end
        for i = 1:numel(f), fx('row', fv, sprintf('%s,%s:%s', name, o{1}, f{i}), oo_.(o{1}).(f{i})); end
    end
    U = [];
    if isfield(oo_, 'Smoother') && isfield(oo_.Smoother, 'State_uncertainty'), U = oo_.Smoother.State_uncertainty; end
    if options_.smoothed_state_uncertainty && ~isempty(U)
        for i = 1:M_.endo_nbr
            if startsWith(name, 'sw') && ~ismember(M_.endo_names{i}, swvars), continue, end
            fx('row', fv, sprintf('%s,variance:%s', name, M_.endo_names{i}), U(i, i, :));
        end
    end
    if ~startsWith(name, {'sw', 'nkm', 'rw'}) && isfield(oo_.Smoother, 'Init_State_Vector')
        fx('row', fv, sprintf('%s,initial_state:all', name), oo_.Smoother.Init_State_Vector);
    end
    steps = options_.filter_step_ahead;
    if ~isempty(steps) && isfield(oo_, 'FilteredVariablesKStepAhead')
        F = oo_.FilteredVariablesKStepAhead;
        for i = 1:M_.endo_nbr
            if startsWith(name, 'sw') && ~ismember(M_.endo_names{i}, swvars), continue, end
            for k = 1:size(F, 1), fx('row', fv, sprintf('%s,filtered%d:%s', name, steps(k), M_.endo_names{i}), F(k, i, :)); end
        end
    end
    if options_.filter_covariance
        V = oo_.Smoother.Variance; K = oo_.FilteredVariablesKStepAheadVariances;
        for i = 1:M_.endo_nbr, for j = 1:M_.endo_nbr
            fx('row', fv, sprintf('%s,filter_variance_%d:%s', name, j, M_.endo_names{i}), V(i, j, :));
            for k = 1:size(K, 1), fx('row', fv, sprintf('%s,filter_variance%d_%d:%s', name, steps(k), j, M_.endo_names{i}), K(k, i, j, :)); end
        end, end
    end
    if options_.filter_decomposition
        D = oo_.FilteredVariablesShockDecomposition;    % step x variable x shock x period
        for i = 1:M_.endo_nbr, for j = 1:size(D, 3), for k = 1:size(D, 1)
            fx('row', fv, sprintf('%s,filter_decomposition%d_%d:%s', name, steps(k), j, M_.endo_names{i}), D(k, i, j, :));
        end, end, end
    end
    if options_.occbin.smoother.status && isfield(oo_.occbin.smoother, 'regime_history')
        r = oo_.occbin.smoother.regime_history;
        if isfield(r, 'regime')
            fprintf(fi, '%s,regimes,"%s"\n', name, strjoin(arrayfun(@(q) sprintf('%s/%s', strtrim(sprintf('%d ', q.regime)), strtrim(sprintf('%d ', q.regimestart))), r(:)', 'UniformOutput', false), ';'));
        end
    end
    if startsWith(name, 'rw') && contains(name, '_pkf_5')
        % the variances of the smoother with an initial variance of 10: how far they move in 4 runs with all parameters
        % perturbed (last: these runs replace M_, options_ and oo_)
        names = cellstr(M_.endo_names);
        W = variance_noise(name, cases{ic, 2}, U);
        for i = 1:numel(names), fx('row', fv, sprintf('%s,variance_move:%s', name, names{i}), W(i, :)); end
    end
end
substitute(false);
fclose(fi); fclose(fv);
fprintf('make_fixtures_calib: done\n');

function [status, msg, stopped_in] = run_dynare(name) %#ok<INUSD>
% stopped_in: the functions of the error's stack, from the innermost to the driver
status = 'ok'; msg = ''; stopped_in = '';
evalc('try, dynare(name, ''noclearall'', ''nograph''); catch e, status = ''error''; msg = e.message; stopped_in = strjoin({e.stack.name}, '' < ''); end');
stopped_in = regexprep(stopped_in, ' < driver.*$', '');
end

function W = variance_noise(name, lines, U)
% the case again with M_.params and the mode file replaced by p*(1 + 1e-13*s), s = +-1, before the estimation command (4 runs, as
% make_fixtures.m): the largest |variance - U| of each variable and period
global M_ oo_
stream = RandStream('mt19937ar', 'Seed', 20261222);
mode = load('NKM_mh_mode_saved.mat');
np = numel(M_.params); n = size(U, 1);
S = 2 * (rand(stream, np + numel(mode.xparam1), 4) > 0.5) - 1;
W = zeros(n, size(U, 3));
k = find(startsWith(lines, 'estimation('));
for r = 1:4
    m = mode;
    m.xparam1 = mode.xparam1(:) .* (1 + 1e-13 * S(np+1:end, r));
    save('l45_perturbed_mode.mat', '-struct', 'm');
    signs = S(1:np, r); %#ok<NASGU>
    save('l45_signs.mat', 'signs');
    pname = sprintf('k_%s_move%d', name, r);
    plines = strrep(lines, 'NKM_mh_mode_saved', 'l45_perturbed_mode');
    write_mod(pname, [plines(1:k-1), {'l45_s = load(''l45_signs.mat'');', 'M_.params = M_.params .* (1 + 1e-13 * l45_s.signs);'}, plines(k:end)]);
    clear_globals();
    global M_ oo_ %#ok<REDEFGL>
    evalc('dynare(pname, ''noclearall'', ''nograph'')');
    V = oo_.Smoother.State_uncertainty;
    for i = 1:n, W(i, :) = max(W(i, :), abs(squeeze(V(i, i, :) - U(i, i, :)))', 'includenan'); end
end
end

function substitute(on)
% puts the substitute of the mex file kalman_steady_state in the current folder, or takes it away
f = fullfile(pwd, 'kalman_steady_state.m');
if on == (exist(f, 'file') == 2), return, end
if on, write_substitute(f); else, delete(f); end
rehash; clear kalman_steady_state
if on, assert(strcmp(which('kalman_steady_state'), f), 'the substitute is not the file MATLAB calls'); end
if ~on, assert(contains(which('kalman_steady_state'), 'mex'), 'the mex file is not the file MATLAB calls'); end
end

function write_substitute(f)
% (the text of make_fixtures.m)
fid = fopen(f, 'w');
fprintf(fid, '%s\n', 'function P = kalman_steady_state(Tt, QQ, Zt, H)', ...
    '% NOT Dynare''s solver: the fixed point of the variance recursion of the Kalman filter, iterated from QQ until the', ...
    '% changes stop getting smaller (rounding), which must be below 1e-10 (relative); otherwise an error.', ...
    'T = Tt''; Z = Zt''; if nargin < 4, H = zeros(size(Z, 1)); end', ...
    'P = QQ; best = Inf; still = 0;', ...
    'for i = 1:200000', ...
    '    PZ = P*Z''; P1 = T*(P - PZ*((Z*PZ + H)\PZ''))*T'' + QQ; P1 = (P1 + P1'')/2;', ...
    '    d = max(abs(P1(:) - P(:)))/max(abs(P1(:))); P = P1;', ...
    '    if d < best, best = d; still = 0; else, still = still + 1; end', ...
    '    if still >= 200 && d <= 1e-10, return, end', ...
    'end', ...
    'error(''substitute of kalman_steady_state: the recursion does not settle'');', 'end');
fclose(fid);
end

function cases = read_cases(file)
% {{name, kind}, {lines}} of each '=== name | kind' section
cases = cell(0, 2);
for l = regexp(fileread(file), '\r?\n', 'split')
    s = l{1};
    if startsWith(s, '===')
        cases(end+1, :) = {strtrim(strsplit(extractAfter(s, '==='), '|')), {}}; %#ok<AGROW>
    elseif ~startsWith(s, '#') && ~isempty(strtrim(s))
        cases{end, 2}{end+1} = s;
    end
end
end

function write_mod(name, lines)
% after the estimation command, its results are kept in l45_estimation (base workspace)
k = find(startsWith(lines, 'estimation('));
lines = [lines(1:k), {'verbatim;', 'l45_estimation = oo_;', 'end;'}, lines(k+1:end)];
fm = fopen([name '.mod'], 'w');
fprintf(fm, '%s\n', lines{:});
fclose(fm);
end

function clear_globals()
% (clear functions: occbin.solver keeps the matrices of the last model in persistent variables)
evalin('base', 'clear global M_ oo_ options_ estim_params_ bayestopt_ oo_recursive_ dataset_ dataset_info estimation_info');
clear functions; %#ok<CLFUNC>
end

function s = clean(s)
% one line, no double quotes, no folder names
s = strtrim(regexprep(strrep(s, '"', ''''), '\s+', ' '));
s = regexprep(s, '/[^'' ,:]*/', '');
end
