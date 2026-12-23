% Per-period trace of MATLAB Dynare 7.2's piecewise Kalman filter (PKF) likelihood for the NKM
% model, and the code coverage of the OccBin filter routines (see README.md). Writes
% pkf_trace.csv and pkf_coverage.txt. Run it through run_matlab.sh make_pkf_trace. Uses MATLAB
% Dynare 7.2 routines only; no values are typed in here.
%
% The trace comes from a copy of matlab/kalman/likelihood/missing_observations_kalman_filter.m,
% written into the (temporary) current folder, which MATLAB then uses instead of the original:
% the copy differs only by one inserted line that stores the per-period quantities in a global.
% The value of the likelihood through the copy is checked against the original, bit for bit.

% Runs stock Dynare 7.2 (../_common/use_stock_dynare72.m: the .orig-72 copies of the locally patched files of the install,
% PORTING_STATUS.md, "Local patches in the Dynare 7.2 installs"); the status text goes into the header of each fixture.
stock_status = use_stock_dynare72();
fprintf('Dynare files: %s\n', stock_status);
outdir = getenv('OUT_DIR');
dynare_root = fileparts(which('dynare'));
local_root = pwd;   % use_stock_dynare72 puts the stock copy of +occbin/solver.m under the current folder
t = readtable('nkm_mode_file_point.csv', 'TextType', 'string');
global PKF_TRACE

dynare('nkm_pkf', 'noclearall', 'nograph')
[dataset_, dataset_info] = makedataset(options_);
options_ = select_qz_criterium_value(options_);
bounds = prior_bounds(bayestopt_, options_.prior_trunc);
names = M_.endo_names;
points = {'prior_mean', bayestopt_.p1; 'mode_file_point', t.value};
% optional: also trace draws of pkf_branch_scan.csv, e.g. TRACE_DRAWS=7,37
if ~isempty(getenv('TRACE_DRAWS'))
    scan = readtable('pkf_branch_scan.csv', 'CommentStyle', '#');
    for d = str2double(strsplit(getenv('TRACE_DRAWS'), ','))
        points(end+1, :) = {sprintf('draw_%d', d), scan{scan.draw == d, bayestopt_.name'}'};
    end
end
call = @(x, opt) dsge_likelihood(x, dataset_, dataset_info, opt, M_, estim_params_, bayestopt_, bounds, ...
                                 oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);

% objective values through the original filter
fval_original = zeros(size(points, 1), 1);
for p = 1:size(points, 1)
    fval_original(p) = call(points{p, 2}, options_);
end

% coverage: which lines of the OccBin filter routines run, at both points
routines = {'kalman_update_engine', 'kalman_update_algo_1', 'solve_one_constraint', 'check_regimes', ...
            'missing_observations_kalman_filter', 'solver', 'mkdatap_anticipated_dyn'};
fid = fopen(fullfile(outdir, 'pkf_coverage.txt'), 'w');
fprintf(fid, '# Lines of Dynare 7.2 routines executed by the PKF likelihood of nkm_pkf.mod. Written by make_pkf_trace.m.\n');
fprintf(fid, '# Format: point, routine, line number, number of executions\n');
fprintf(fid, '# Dynare files: %s\n', stock_status);
for p = 1:2
    profile clear
    profile on
    call(points{p, 2}, options_);
    profile off
    info = profile('info');
    for k = 1:numel(info.FunctionTable)
        ft = info.FunctionTable(k);
        [~, base] = fileparts(ft.FileName);
        if ~any(strcmp(base, routines)) || ~(startsWith(ft.FileName, dynare_root) || startsWith(ft.FileName, local_root))
            continue
        end
        lines = ft.ExecutedLines;
        for j = 1:size(lines, 1)
            fprintf(fid, '%s,%s,%d,%d\n', points{p, 1}, base, lines(j, 1), lines(j, 2));
        end
    end
end
fclose(fid);

% shadow copy of missing_observations_kalman_filter.m with one line that stores the trace
src = fileread(fullfile(dynare_root, 'kalman', 'likelihood', 'missing_observations_kalman_filter.m'));
anchor = sprintf('lik(1:s) = .5*lik(1:s);\n');
assert(numel(strfind(src, anchor)) == 1, 'trace anchor not found');
probe = ['global PKF_TRACE; if occbin_.status, PKF_TRACE = struct(''lik'', lik, ''s'', s, ''regimes'', regimes_, ' ...
         '''a0'', a0, ''a1'', a1, ''P1'', P1); end' newline];
fid = fopen('missing_observations_kalman_filter.m', 'w');
fwrite(fid, strrep(src, anchor, [anchor probe]));
fclose(fid);
clear functions
rehash
assert(startsWith(which('missing_observations_kalman_filter'), pwd), 'the shadow copy is not used');

fid = fopen(fullfile(outdir, 'pkf_trace.csv'), 'w');
fprintf(fid, '# Per-period trace of the PKF likelihood of nkm_pkf.mod. Written by make_pkf_trace.m; do not edit.\n');
fprintf(fid, '# Dynare %s, MATLAB %s, %s, %s\n', dynare_version(), version, computer, char(datetime('today', 'Format', 'yyyy-MM-dd')));
fprintf(fid, '# Dynare files: %s\n', stock_status);
fprintf(fid, 'point,period,quantity,row,col,name,value\n');
w = @(pt, per, q, r, c, n, v) fprintf(fid, '%s,%s,%s,%s,%s,%s,%.17g\n', pt, per, q, r, c, n, v);
s = @(k) sprintf('%d', k);
% restricted state vector: dr.restrict_var_list is in decision-rule order
rvl = oo_.dr.order_var(oo_.dr.restrict_var_list);
for k = 1:numel(rvl)
    w('', '', 'state', s(k), '', names{rvl(k)}, rvl(k));
end
for p = 1:size(points, 1)
    x = points{p, 2};
    PKF_TRACE = [];
    fval = call(x, options_);
    assert(fval == fval_original(p), 'the shadow copy changes the likelihood');
    w(points{p, 1}, '', 'objective', '', '', '', fval);
    tr = PKF_TRACE;
    for per = 1:tr.s
        w(points{p, 1}, s(per), 'lik', '', '', '', tr.lik(per));
        r = tr.regimes(per);
        for k = 1:numel(r.regime)
            w(points{p, 1}, s(per), 'regime_1', '', s(k), '', r.regime(k));
            w(points{p, 1}, s(per), 'regimestart_1', '', s(k), '', r.regimestart(k));
        end
        for i = 1:numel(rvl)
            w(points{p, 1}, s(per), 'a0', s(i), '', names{rvl(i)}, tr.a0(i, per));
            w(points{p, 1}, s(per), 'a1', s(i), '', names{rvl(i)}, tr.a1(i, per));
            for j = 1:numel(rvl)
                w(points{p, 1}, s(per), 'P1', s(i), s(j), '', tr.P1(i, j, per));
            end
        end
    end
    % the plain linear Kalman filter at the same point (OccBin off, full filter in every period)
    opt_lin = options_;
    opt_lin.occbin.likelihood.status = false;
    opt_lin.riccati_tol = -1;
    w(points{p, 1}, '', 'objective_linear', '', '', '', call(x, opt_lin));
end
fclose(fid);
fprintf('make_pkf_trace: done\n');
