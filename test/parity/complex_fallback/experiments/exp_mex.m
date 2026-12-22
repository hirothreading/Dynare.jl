% perfect_foresight_problem (MEX, Dynare 7.2) and the M-code dynamic functions on pf_rbc.mod at points with h < 0.
global M_ oo_ options_
dynare pfx noclearall nograph
n = M_.endo_nbr; ss = oo_.steady_state; ih = find(strcmp(M_.endo_names, 'h')); iA = find(strcmp(M_.exo_names, 'A'));
periods = 2;
for Aval = [0 1]
    exo = repmat(oo_.exo_steady_state', periods+2, 1); exo(2, iA) = Aval;
    y = repmat(ss, periods, 1); y(ih) = -0.1;   % h < 0 in period 1
    [res, J] = perfect_foresight_problem(y, ss, ss, exo, M_.params, ss, periods, M_, options_);
    fprintf('MEX A=%g: isreal(res) %d, NaN residuals at %s, isreal(J) %d, NaN in J: %d entries (rows %s)\n', Aval, isreal(res), mat2str(find(isnan(res))'), isreal(J), nnz(isnan(J)), mat2str(unique(find(any(isnan(J), 2)))'));
    fprintf('   residuals: %s\n', mat2str(res', 6));
    % the same period with the M-code functions
    z = [ss; y(1:n); y(n+1:2*n)];
    [r, T_order, T] = pfx.dynamic_resid(z, exo(2, :), M_.params, ss);
    g1 = pfx.dynamic_g1(z, exo(2, :), M_.params, ss, M_.dynamic_g1_sparse_rowval, M_.dynamic_g1_sparse_colval, M_.dynamic_g1_sparse_colptr, T_order, T);
    fprintf('M-code A=%g: isreal(r) %d, r = %s; isreal(T) %d; isreal(g1) %d, imag(g1) nonzero at %d entries\n', Aval, isreal(r), mat2str(r.', 6), isreal(T), isreal(g1), nnz(imag(g1)));
end
