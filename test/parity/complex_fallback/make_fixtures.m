% MATLAB Dynare 7.2 fixtures for test_complex_fallback.jl: the model functions of cplx.mod evaluated at
% points where c < 0 (MATLAB's complex arithmetic), and what the MEX file perfect_foresight_problem
% makes of them. Run through run_matlab.sh. No expected value is typed in here.
%
% Output (OUT_DIR): fixtures.csv, rows point,object,index,real,imag (%.17g):
%   dynamic_resid (equation), dynamic_g1 (column-major index of the dense 4 x 14 Jacobian),
%   static_resid, static_g1 (dense 4 x 4), mex_resid, mex_jacobian (dense 4 x 4, current period;
%   NaN where the MEX file turned a complex value into NaN).
% The points (inputs) are written as rows point,input,index,value,0: y (12 values: lag, current,
% lead of the 4 variables), x (2 values), ys (static point, 4 values).
outdir = getenv('OUT_DIR');
assert(~isempty(outdir), 'OUT_DIR is not set');
global M_ oo_ options_
dynare cplx noclearall nograph
v = ver('MATLAB');
fid = fopen(fullfile(outdir, 'fixtures.csv'), 'w');
fprintf(fid, '# MATLAB Dynare 7.2 fixtures (make_fixtures.m); machine: %s, %s; MATLAB %s %s; %s\n', computer('arch'), ...
        strtrim(evalc('system(''uname -m'');')), v.Version, v.Release, char(datetime('now', 'Format', 'yyyy-MM-dd')));
fprintf(fid, 'point,object,index,real,imag\n');
n = M_.endo_nbr;
% points: [c(-1), c, c(+1)] and A, and the static point
pts = { 'positive', [0.8 0.9 1.1], 1, 0.7;
        'A0_negative', [-0.8 -0.9 -1.1], 0, -0.7;
        'A1_negative', [-0.8 -0.9 -1.1], 1, -0.7;
        'mixed', [0.8 -0.9 1.1], 0, -0.4 };
ic = find(strcmp(M_.endo_names, 'c'));
for p = 1:size(pts, 1)
    name = pts{p, 1};
    yl = 0.5*ones(n, 1); yc = 0.6*ones(n, 1); yf = 0.7*ones(n, 1);
    yl(ic) = pts{p, 2}(1); yc(ic) = pts{p, 2}(2); yf(ic) = pts{p, 2}(3);
    z = [yl; yc; yf];
    x = [pts{p, 3}, 0.01];
    ys = 0.5*ones(n, 1); ys(ic) = pts{p, 4};
    rows(fid, name, 'input_y', z, 0*z);
    rows(fid, name, 'input_x', x(:), 0*x(:));
    rows(fid, name, 'input_ys', ys, 0*ys);
    [r, T_order, T] = cplx.dynamic_resid(z, x, M_.params, ys);
    g1 = full(cplx.dynamic_g1(z, x, M_.params, ys, M_.dynamic_g1_sparse_rowval, M_.dynamic_g1_sparse_colval, M_.dynamic_g1_sparse_colptr, T_order, T));
    rows(fid, name, 'dynamic_resid', real(r), imag(r));
    rows(fid, name, 'dynamic_g1', real(g1(:)), imag(g1(:)));
    [rs, Ts_order, Ts] = cplx.static_resid(ys, x, M_.params);
    gs = full(cplx.static_g1(ys, x, M_.params, M_.static_g1_sparse_rowval, M_.static_g1_sparse_colval, M_.static_g1_sparse_colptr, Ts_order, Ts));
    rows(fid, name, 'static_resid', real(rs), imag(rs));
    rows(fid, name, 'static_g1', real(gs(:)), imag(gs(:)));
    % the MEX file, one period: y0 = lag, y = current, yT = lead; exo rows: initial, period 1, terminal
    exo = [x; x; x];
    [res, J] = perfect_foresight_problem(yc, yl, yf, exo, M_.params, ys, 1, M_, options_);
    J = full(J);
    rows(fid, name, 'mex_resid', res, 0*res);
    rows(fid, name, 'mex_jacobian', J(:), 0*J(:));
end
fclose(fid);

function rows(fid, point, object, re, im)
for i = 1:numel(re)
    fprintf(fid, '%s,%s,%d,%.17g,%.17g\n', point, object, i, re(i), im(i));
end
end
