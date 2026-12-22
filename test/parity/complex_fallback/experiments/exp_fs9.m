% fs2000 at mst = -1.19048 (mode_check point 9 of fs_mc): the complex steady state of the block,
% and the complex entries of the dynamic Jacobian at its real part (MATLAB's arithmetic, Dynare 7.2).
global M_ oo_ options_ estim_params_ bayestopt_
dynare fsx noclearall nograph
var_list_ = {};
[dataset_, dataset_info, xparam1, hh, M_, options_, oo_, estim_params_, bayestopt_, bounds] = dynare_estimation_init(var_list_, M_.dname, [], M_, options_, oo_, estim_params_, bayestopt_);
ipar = find(strcmp(bayestopt_.name, 'mst'));
for z = [-1.19048424791332, -1.9246105605872101]
xx = xparam1; xx(ipar) = z;
M2 = set_all_parameters(xx, estim_params_, M_);
exo = [oo_.exo_steady_state; oo_.exo_det_steady_state];
[ys, params] = fsx.steadystate(oo_.steady_state, exo, M2.params);
fprintf('mst = %.17g\nparams = %s\n', z, mat2str(params', 17));
for i = 1:numel(ys), fprintf('ys(%d) = %.17g %+.17gi\n', i, real(ys(i)), imag(ys(i))); end
ys = real(ys);
[rd, Td_order, Td] = fsx.dynamic_resid(repmat(ys, 3, 1), exo, params, ys);
g1 = fsx.dynamic_g1(repmat(ys, 3, 1), exo, params, ys, M_.dynamic_g1_sparse_rowval, M_.dynamic_g1_sparse_colval, M_.dynamic_g1_sparse_colptr, Td_order, Td);
[r, c, v] = find(g1);
for k = 1:numel(v)
    if imag(v(k)) ~= 0, fprintf('g1(%d,%d) = %.17g %+.17gi\n', r(k), c(k), real(v(k)), imag(v(k))); end
end
for k = 1:numel(Td), if imag(Td(k)) ~= 0, fprintf('T(%d) = %.17g %+.17gi\n', k, real(Td(k)), imag(Td(k))); end, end
end
% complex powers, logs and square roots of negative numbers
for x = [-0.5, -1.7, -3.3e-3]
    for p = [0.33, 0.64, -0.67, 1.33]
        w = x^p; fprintf('pow %.17g %.17g = %.17g %+.17gi\n', x, p, real(w), imag(w));
    end
    w = log(x); fprintf('log %.17g = %.17g %+.17gi\n', x, real(w), imag(w));
    w = sqrt(x); fprintf('sqrt %.17g = %.17g %+.17gi\n', x, real(w), imag(w));
end
