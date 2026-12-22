% steady(solve_algo=6); check; on example3ss (case a06): which steady state check uses, and the
% imaginary parts of the dynamic Jacobian at the steady state of steady.
global M_ oo_ options_
dynare a06_solve_algo6 noclearall nograph
fprintf('oo_.steady_state = %s\n', mat2str(oo_.steady_state', 17));
fprintf('oo_.dr.ys = %s\n', mat2str(oo_.dr.ys', 17));
ev = oo_.dr.eigval; fprintf('eigenvalues (moduli) = %s\n', mat2str(sort(abs(ev))', 6));
z = repmat(oo_.steady_state, 3, 1); x = oo_.exo_steady_state';
[r, To, T] = a06_solve_algo6.dynamic_resid(z, x, M_.params, oo_.steady_state);
g1 = a06_solve_algo6.dynamic_g1(z, x, M_.params, oo_.steady_state, M_.dynamic_g1_sparse_rowval, M_.dynamic_g1_sparse_colval, M_.dynamic_g1_sparse_colptr, To, T);
fprintf('at oo_.steady_state: isreal(g1) %d, max|imag g1| %g\n', isreal(g1), full(max(abs(imag(g1(:))))));
for k = 1:3
    [ys, params, info] = evaluate_steady_state(oo_.steady_state, [oo_.exo_steady_state; oo_.exo_det_steady_state], M_, options_, true);
    fprintf('evaluate_steady_state again (%d): info %s, ys = %s\n', k, mat2str(info), mat2str(ys', 8));
end
