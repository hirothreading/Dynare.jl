function [r, j] = e3wrap(x, exo, M_)
persistent it
if isempty(it), it = 0; end
[r, T_order, T] = e3pre.static_resid(x, exo, M_.params);
j = e3pre.static_g1(x, exo, M_.params, M_.static_g1_sparse_rowval, M_.static_g1_sparse_colval, M_.static_g1_sparse_colptr, T_order, T);
fprintf('  eval %d: isreal(x) %d max|imag x| %.3g, isreal(r) %d, max|r| %.3g, isreal(j) %d\n', it, isreal(x), max(abs(imag(x))), isreal(r), max(abs(r)), isreal(j));
it = it + 1;
end
