% The diffuse smoother cases whose results the bugs of MATLAB Dynare 7.2's two diffuse smoothers spoil, with the bugs
% corrected (../_common/use_fixed_diffuse_smoother72.m, which names each corrected line and its equation): README.md, "The
% diffuse smoother with the corrected lines". Run it through run_matlab_smoother_diffuse_fixed.sh. No expected value is
% typed in here.
%
% Each case of cases_smoother_diffuse.txt runs stock and corrected, <case> with kalman_algo 3 and <case>_ka4 with 4:
%   set h3_n1: the cases that run missing_DiffuseKalmanSmootherH3_Z.m, <case>_ka4 and, after code 420, dsum_*, est_dsum
%   set h1: the cases that run missing_DiffuseKalmanSmootherH1_Z.m to its end, kalman_algo 3
% Output (OUT_DIR):
%   fixtures_smoother_diffuse_fixed.csv  ragged rows, no header: set,case,object,variable,values, as
%       fixtures_smoother_diffuse.csv, from the corrected runs: the variances and, for the set h1, every series
%   fixtures_smoother_diffuse_fixed_info.csv  set,case,quantity,value: series_moved (the largest change of any series between
%       the two runs), variances_changed (the number of elements of the upper triangles that change by more than
%       1e-9*max(1,|stock|)), largest_change of the variances, last_period where one changes
stock_status = use_stock_dynare72();
addpath(pwd);
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR is not set');
global M_ options_ oo_ estim_params_ bayestopt_
h3 = {'d3m_ok_ka4', 'd3m_me_ka4', 'est_d3m_ka4', 'd3e_ok_ka4', 'd3e_me_ka4', 'dsum_ok', 'dsum_ok_ka4', 'dsum_me', 'dsum_me_ka4', 'est_dsum', 'est_dsum_ka4'};
h1 = {'d3m_ok', 'd3m_me', 'd3m_mecor', 'est_d3m', 'd3e_ok', 'd3e_me', 'd3e_mecor', 'd3x_missing'};
runs = [repmat({'h3_n1'}, numel(h3), 1), h3'; repmat({'h1'}, numel(h1), 1), h1'];
statuses = sprintf('%s; set h3_n1: the same, %s; set h1: the same, %s', stock_status, use_fixed_diffuse_smoother72('h3_n1'), use_fixed_diffuse_smoother72('h1'));
fprintf('Dynare files: %s\n', statuses);
fv = fopen(fullfile(outdir, 'fixtures_smoother_diffuse_fixed.csv'), 'w');
fi = fopen(fullfile(outdir, 'fixtures_smoother_diffuse_fixed_info.csv'), 'w');
fx('header', fv, 'The diffuse smoother of corrected MATLAB (README.md), ragged rows without header: set,case,object,variable,values', 'make_fixtures_smoother_diffuse_fixed.m', statuses);
fx('header', fi, 'The diffuse smoother, stock against corrected MATLAB (README.md)', 'make_fixtures_smoother_diffuse_fixed.m', statuses);
fprintf(fi, 'set,case,quantity,value\n');
cases = read_cases('cases_smoother_diffuse.txt');
objects = {'SmoothedVariables', 'UpdatedVariables', 'FilteredVariables', 'SmoothedShocks', 'SmoothedMeasurementErrors'};
for ir = 1:size(runs, 1)
    [set, c] = runs{ir, :};
    ka4 = endsWith(c, '_ka4');
    lines = cases{strcmp(cases(:, 1), regexprep(c, '_ka4$', '')), 2};
    if ka4, lines = strrep(lines, 'diffuse_filter)', 'diffuse_filter, kalman_algo=4)'); end
    assert(contains(lines{end}, 'diffuse_filter'));
    lines = [lines(1:end-1), {'options_.smoothed_state_uncertainty = true;'}, lines(end)];
    r = struct();
    for variant = {'stock', 'fixed'}
        if strcmp(variant{1}, 'stock'), use_fixed_diffuse_smoother72('off'); else, use_fixed_diffuse_smoother72(set); end
        name = sprintf('f_%s_%s', c, variant{1});
        write_mod(name, lines);
        fx('clear');
        global M_ options_ oo_ estim_params_ bayestopt_ %#ok<REDEFGL>
        status = 'ok'; msg = '';
        out = evalc('try, dynare(name, ''noclearall'', ''nograph''); catch e, status = ''error''; msg = e.message; end');
        univariate = contains(out, 'Switching to univariate filter');
        fprintf('CASE %s %s %s: %s %s (univariate %d)\n', set, c, variant{1}, status, msg, univariate);
        assert(strcmp(status, 'ok') && univariate == (strcmp(set, 'h3_n1') && ~ka4), 'not the smoother that the set corrects');
        endo = cellstr(M_.endo_names);
        rows = cell(0, 3);
        for o = objects
            if ~isfield(oo_, o{1}), continue, end
            f = fieldnames(oo_.(o{1}));
            for i = 1:numel(f), rows(end+1, :) = {o{1}, f{i}, oo_.(o{1}).(f{i})(:)}; end %#ok<SAGROW>
        end
        rows(end+1, :) = {'Smoother.Init_State_Vector', 'all', oo_.Smoother.Init_State_Vector(:)}; %#ok<SAGROW>
        if isfield(oo_, 'FilteredVariablesKStepAhead') && size(oo_.FilteredVariablesKStepAhead, 1) >= 3
            for i = 1:numel(endo), rows(end+1, :) = {'FilteredVariablesKStepAhead.step3', endo{i}, reshape(oo_.FilteredVariablesKStepAhead(3, i, :), [], 1)}; end %#ok<SAGROW>
        end
        U = oo_.Smoother.State_uncertainty;
        urows = cell(0, 3);
        for i = 1:numel(endo), for j = i:numel(endo), urows(end+1, :) = {'Smoother.State_uncertainty', [endo{i} ':' endo{j}], reshape(U(i, j, :), [], 1)}; end, end %#ok<SAGROW>
        r.(variant{1}) = {rows, urows};
    end
    assert(isequal(r.stock{1}(:, 1:2), r.fixed{1}(:, 1:2)));
    written = r.fixed{2};
    if strcmp(set, 'h1'), written = [r.fixed{1}; written]; end %#ok<AGROW>
    for i = 1:size(written, 1), fx('row', fv, strjoin([{set, c}, written(i, 1:2)], ','), written{i, 3}); end
    moved = 0;
    for i = 1:size(r.stock{1}, 1), moved = max(moved, difference(r.stock{1}{i, 3}, r.fixed{1}{i, 3})); end
    a = [r.stock{2}{:, 3}]; b = [r.fixed{2}{:, 3}];        % period x element
    gap = abs(a - b);
    last = find(any(gap > 0, 2), 1, 'last');
    if isempty(last), last = 0; end
    q = {'series_moved', moved; 'variances_changed', sum(gap > 1e-9 * max(1, abs(a)), 'all'); 'largest_change', max(gap, [], 'all'); 'last_period', last};
    for k = 1:size(q, 1)
        fprintf(fi, '%s,%s,%s,%.17g\n', set, c, q{k, :});
        fprintf('RESULT %s %s %s %.6g\n', set, c, q{k, :});
    end
end
fclose(fv); fclose(fi);
use_fixed_diffuse_smoother72('off');
fprintf('make_fixtures_smoother_diffuse_fixed: done\n');

function d = difference(a, b)
% 0 if a and b are the same numbers (NaN at the same places)
d = 0;
if isequaln(a, b), return, end
d = max(abs(a - b));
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

function write_mod(name, lines)
fm = fopen([name '.mod'], 'w');
fprintf(fm, '%s\n', lines{:});
fclose(fm);
end
