% dsge_likelihood (Dynare 7.2) on fs2000 at the mst < 0 points of the mode_check grids of ../estimation_options2:
% info, and where complex numbers appear (steady state, static residuals, dynamic Jacobian).
global M_ oo_ options_ estim_params_ bayestopt_
dynare fsx noclearall nograph
var_list_ = {};
[dataset_, dataset_info, xparam1, hh, M_, options_, oo_, estim_params_, bayestopt_, bounds] = dynare_estimation_init(var_list_, M_.dname, [], M_, options_, oo_, estim_params_, bayestopt_);
ipar = find(strcmp(bayestopt_.name, 'mst'));
L = readlines('fixtures_values.csv');
fo = fopen('fs_points.csv', 'w');
fprintf(fo, 'run,point,mst,fval,info1,info2,ss_isreal,static_isreal,static_maximag,static_maxabs,g1_isreal,g1_maximag\n');
for run = {'fs_mc', 'fs_mc_opts', 'fs_mc_inf'}
    k = find(startsWith(L, [run{1} ',mode_check.grid,' num2str(ipar) ',']));
    z = str2double(strsplit(L(k), ',')); z = z(4:end);
    for i = 1:numel(z)
        if z(i) >= 0.5, continue, end
        xx = xparam1; xx(ipar) = z(i);
        [fval, info, exit_flag] = dsge_likelihood(xx, dataset_, dataset_info, options_, M_, estim_params_, bayestopt_, bounds, oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
        M2 = set_all_parameters(xx, estim_params_, M_);
        exo = [oo_.exo_steady_state; oo_.exo_det_steady_state];
        [ys, params, info_ss] = evaluate_steady_state(oo_.steady_state, exo, M2, options_, true);
        [r, T_order, T] = fsx.static_resid(ys, exo, params);
        [rd, Td_order, Td] = fsx.dynamic_resid(repmat(ys, 3, 1), exo, params, ys);
        g1 = fsx.dynamic_g1(repmat(ys, 3, 1), exo, params, ys, M_.dynamic_g1_sparse_rowval, M_.dynamic_g1_sparse_colval, M_.dynamic_g1_sparse_colptr, Td_order, Td);
        fprintf(fo, '%s,%d,%.17g,%.17g,%d,%.17g,%d,%d,%.3g,%.3g,%d,%.3g\n', run{1}, i, z(i), fval, info(1), info(2), isreal(ys), isreal(r), max(abs(imag(r))), max(abs(r)), isreal(g1), full(max(abs(imag(g1(:))))));
        fprintf('%s %d mst=%g: fval %g info %d (%g) ss_info %d; static isreal %d maximag %.3g; g1 isreal %d maximag %.3g\n', run{1}, i, z(i), fval, info(1), info(2), info_ss(1), isreal(r), max(abs(imag(r))), isreal(g1), full(max(abs(imag(g1(:))))));
    end
end
fclose(fo);
