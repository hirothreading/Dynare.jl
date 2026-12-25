% Fixtures of test/parity/occbin_filter_options (README.md, "The variances with the corrected N_1 line"): the variances
% of the OccBin smoother with diffuse periods, from stock Dynare 7.2 and from Dynare 7.2 with the N_1 line of
% missing_DiffuseKalmanSmootherH3_Z.m corrected (../_common/use_fixed_diffuse_smoother72.m). Run it through
% run_matlab_fixed_n1.sh. No expected value is typed in here.
%
% Cases: those of cases_smoother.txt with diffuse_filter and smoothed_state_uncertainty and a unit root, and
% cases_fixed_n1.txt; each runs twice, stock and fixed. Output (OUT_DIR):
%   fixtures_fixed_n1_status.csv  case,quantity,value: last_period (the last period where a variance changes, 0: only
%       period 0, -1: none), changed (the number of elements of the variances, periods 0 to 75, that change by more than
%       1e-9*max(1,|stock|)), largest_change, series_moved (the largest change of any smoothed, updated or k-step ahead variable
%       or shock) and regimes_equal (1: the same regimes)
%   fixtures_fixed_n1.csv  ragged rows without header: case,variant,object,variable,values (%.17g):
%       covariance  a:b  Init_State_uncertainty, then State_uncertainty of periods 1 to 6 (both variants)
%       variance    a    the diagonal of State_uncertainty, every period (both variants)
%       smoothed, updated, filtered1, filtered4  a  every period (variant fixed; the variables of fixtures_smoother.csv)
% The script stops if a variance after period 6 changes: the fixtures would not show it.
stock_status = use_stock_dynare72();
addpath(pwd);
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR is not set');
global M_ options_ oo_ estim_params_ bayestopt_
fixed_status = use_fixed_diffuse_smoother72('h3_n1');
statuses = sprintf('variant stock: %s; variant fixed: the same, %s', stock_status, fixed_status);
fprintf('Dynare files: %s\n', statuses);
f = fopen(fullfile(outdir, 'fixtures_fixed_n1.csv'), 'w');
fi = fopen(fullfile(outdir, 'fixtures_fixed_n1_status.csv'), 'w');
fx('header', f, 'The OccBin smoother with diffuse periods, stock and corrected MATLAB (README.md), ragged rows without header: case,variant,object,variable,values', 'make_fixtures_fixed_n1.m', statuses);
fx('header', fi, 'The OccBin smoother with diffuse periods, stock against corrected MATLAB (README.md)', 'make_fixtures_fixed_n1.m', statuses);
fprintf(fi, 'case,quantity,value\n');
NT = 6;
vars = {'c', 'y', 'inom', 'inomnot', 'lam', 's', 'k', 'q', 'zrw', 'ylev', 'epsg', 'epsi', 'epss', 'epsrw'};
cases = read_cases('cases_smoother.txt');
for ic = 1:size(cases, 1), cases{ic, 2} = cases{ic, 2}(2:end); end      % without the name of the case it is compared with
keep = cellfun(@(l) any(contains(l, 'nkm_rw.inc')) && any(contains(l, 'diffuse_filter') & contains(l, 'smoothed_state_uncertainty')), cases(:, 2));
cases = [cases(keep, :); read_cases('cases_fixed_n1.txt')];
for ic = 1:size(cases, 1)
    name = cases{ic, 1};
    R = struct();
    for variant = {'stock', 'fixed'}
        if strcmp(variant{1}, 'stock'), use_fixed_diffuse_smoother72('off'); else, use_fixed_diffuse_smoother72('h3_n1'); end
        mod = sprintf('n_%s_%s', name, variant{1});
        write_mod(mod, cases{ic, 2});
        clear_globals();
        global M_ options_ oo_ estim_params_ bayestopt_ %#ok<REDEFGL>
        t1 = tic;
        status = 'ok'; msg = '';
        evalc('try, dynare(mod, ''noclearall'', ''nograph''); catch e, status = ''error''; msg = e.message; end');
        fprintf('CASE %s %s: %s %s (%.1f s)\n', name, variant{1}, status, msg, toc(t1));
        assert(strcmp(status, 'ok'));
        endo = cellstr(M_.endo_names);
        r = struct();
        r.U = cat(3, oo_.Smoother.Init_State_uncertainty, oo_.Smoother.State_uncertainty);
        r.F = oo_.FilteredVariablesKStepAhead;
        r.series = {struct2cell(oo_.SmoothedVariables), struct2cell(oo_.UpdatedVariables), struct2cell(oo_.SmoothedShocks), oo_.FilteredVariablesKStepAhead};
        r.regimes = {oo_.occbin.smoother.regime_history, oo_.occbin.smoother.realtime_regime_history};
        R.(variant{1}) = r;
        for i = 1:numel(endo)
            for j = i:numel(endo), fx('row', f, sprintf('%s,%s,covariance,%s:%s', name, variant{1}, endo{i}, endo{j}), r.U(i, j, 1:NT+1)); end
        end
        for i = 1:numel(endo), fx('row', f, sprintf('%s,%s,variance,%s', name, variant{1}, endo{i}), r.U(i, i, 2:end)); end
        if strcmp(variant{1}, 'fixed')
            for i = 1:numel(vars)
                if isfield(oo_.SmoothedShocks, vars{i})
                    fx('row', f, sprintf('%s,fixed,smoothed,%s', name, vars{i}), oo_.SmoothedShocks.(vars{i}));
                    continue
                end
                fx('row', f, sprintf('%s,fixed,smoothed,%s', name, vars{i}), oo_.SmoothedVariables.(vars{i}));
                fx('row', f, sprintf('%s,fixed,updated,%s', name, vars{i}), oo_.UpdatedVariables.(vars{i}));
                iv = find(strcmp(endo, vars{i}));
                for k = 1:2, fx('row', f, sprintf('%s,fixed,filtered%d,%s', name, options_.filter_step_ahead(k), vars{i}), r.F(k, iv, :)); end
            end
        end
    end
    a = R.stock; b = R.fixed;
    assert(isequaln(a.U(:, :, NT+2:end), b.U(:, :, NT+2:end)), 'a variance after period %d changes', NT);
    gap = abs(a.U - b.U);
    last = find(any(any(gap > 0, 1), 2), 1, 'last') - 1;
    if isempty(last), last = -1; end
    changed = sum(gap > 1e-9 * max(1, abs(a.U)), 'all');
    moved = 0;
    for k = 1:3, for i = 1:numel(a.series{k}), moved = max(moved, difference(a.series{k}{i}, b.series{k}{i})); end, end
    moved = max(moved, difference(a.series{4}, b.series{4}));
    q = {'last_period', last; 'changed', changed; 'largest_change', max(gap, [], 'all'); 'series_moved', moved; ...
         'regimes_equal', isequaln(a.regimes, b.regimes)};
    for k = 1:size(q, 1)
        fprintf(fi, '%s,%s,%.17g\n', name, q{k, :});
        fprintf('RESULT %s %s %.6g\n', name, q{k, :});
    end
    gt = squeeze(max(max(gap, [], 1), [], 2));
    fprintf('RESULT %s largest change by period 0 to %d: %s\n', name, NT, sprintf('%.2g ', gt(1:NT+1)));
end
fclose(f); fclose(fi);
use_fixed_diffuse_smoother72('off');
fprintf('make_fixtures_fixed_n1: done\n');

function d = difference(a, b)
% 0 if a and b are the same numbers (NaN at the same places)
d = 0;
if isequaln(a, b), return, end
d = max(abs(a(:) - b(:)));
if isnan(d) || ~isequal(isnan(a), isnan(b)), d = Inf; end
end

function cases = read_cases(file)
% {name, {lines}} of each '=== name | description' section
cases = cell(0, 2);
for l = regexp(fileread(file), '\r?\n', 'split')
    s = l{1};
    if startsWith(s, '===')
        n = strtrim(extractBefore(extractAfter(s, '==='), '|'));
        cases(end+1, :) = {n, {}}; %#ok<AGROW>
    elseif ~startsWith(s, '#') && ~isempty(strtrim(s))
        cases{end, 2}{end+1} = s;
    end
end
end

function clear_globals()
evalin('base', 'clear global M_ oo_ options_ estim_params_ bayestopt_ oo_recursive_ dataset_ dataset_info estimation_info');
clear functions; %#ok<CLFUNC> (make_fixtures.m)
end

function write_mod(name, lines)
fm = fopen([name '.mod'], 'w');
fprintf(fm, '%s\n', lines{:});
fclose(fm);
end
