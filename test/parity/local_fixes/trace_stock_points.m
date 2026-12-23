% Per-period trace of stock MATLAB Dynare 7.2's piecewise Kalman filter (PKF) likelihood of
% nkm_pkf.mod at the four points of fixtures_trap.csv (the mode-file point and that point with
% sigz, sigs or sigi times 0.001), with the stock files (../_common/use_stock_dynare72.m), to find
% where Dynare.jl's stock value parts from MATLAB's (README.md). Writes stock_trace.csv. Run it
% through run_matlab.sh trace_stock_points. Uses MATLAB Dynare 7.2 routines only; no values are
% typed in here.
%
% As ../occbin_nkm/make_pkf_trace.m: a copy of kalman/likelihood/missing_observations_kalman_filter.m
% in the (temporary) current folder, which differs by one inserted line that stores the per-period
% quantities in a global; the objective through the copy is checked against the original (and
% against fixtures_trap.csv) bit for bit.

outdir = getenv('OUT_DIR');
status = use_stock_dynare72();
dynare_root = fileparts(which('dynare'));
global PKF_TRACE

dynare('nkm_pkf', 'noclearall', 'nograph')
[dataset_, dataset_info] = makedataset(options_);
options_ = select_qz_criterium_value(options_);
bounds = prior_bounds(bayestopt_, options_.prior_trunc);
names = M_.endo_names;
fixtures = readtable('fixtures_trap.csv', 'CommentStyle', '#', 'TextType', 'string', 'Delimiter', ',');
pnames = unique(fixtures.point, 'stable');
points = cell(numel(pnames), 2);
for p = 1:numel(pnames)
    x = zeros(numel(bayestopt_.name), 1);
    for i = 1:numel(x)
        x(i) = fixtures.value(fixtures.point == pnames(p) & fixtures.quantity == "param" & fixtures.name == bayestopt_.name{i});
    end
    points(p, :) = {char(pnames(p)), x};
end
call = @(x, opt) dsge_likelihood(x, dataset_, dataset_info, opt, M_, estim_params_, bayestopt_, bounds, ...
                                 oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
fval_original = zeros(size(points, 1), 1);
for p = 1:size(points, 1)
    fval_original(p) = call(points{p, 2}, options_);
    committed = fixtures.value(fixtures.point == pnames(p) & fixtures.quantity == "stock_fval");
    assert(isequal(fval_original(p), committed), '%s: objective %.17g is not the committed stock value %.17g', ...
           points{p, 1}, fval_original(p), committed);
end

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
assert(startsWith(which('dsge_likelihood'), pwd), 'the stock dsge_likelihood.m is not used');

fid = fopen(fullfile(outdir, 'stock_trace.csv'), 'w');
fx('header', fid, ['Per-period trace of the PKF likelihood of nkm_pkf.mod at the points of fixtures_trap.csv, ' status], ...
   'trace_stock_points.m');
fprintf(fid, 'point,period,quantity,row,col,name,value\n');
w = @(pt, per, q, r, c, n, v) fprintf(fid, '%s,%s,%s,%s,%s,%s,%.17g\n', pt, per, q, r, c, n, v);
s = @(k) sprintf('%d', k);
rvl = oo_.dr.order_var(oo_.dr.restrict_var_list);
for k = 1:numel(rvl)
    w('', '', 'state', s(k), '', names{rvl(k)}, rvl(k));
end
for p = 1:size(points, 1)
    x = points{p, 2};
    PKF_TRACE = [];
    fval = call(x, options_);
    assert(isequal(fval, fval_original(p)), 'the shadow copy changes the likelihood');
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
end
fclose(fid);
fprintf('trace_stock_points: done\n');
