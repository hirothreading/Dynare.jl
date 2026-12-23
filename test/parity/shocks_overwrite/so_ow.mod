// The second shocks block with overwrite: Sigma_e, Correlation_matrix, H, Correlation_matrix_ME and the deterministic shocks are reset first.
@#include "so_model.inc"
shocks(overwrite);
var e; stderr 0.02;
var u; stderr 0.03;
var v; stderr 0.01;
var e, u = 0.0001;
var c; stderr 0.03;
end;
stoch_simul(order=1, irf=0, nograph, conditional_variance_decomposition=[1 4]);
