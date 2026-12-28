// The model of rbc_common.inc at order 2 with pruning: the IRFs are averages of simulations. No search: the objective only.
// Correlated shocks: the IRFs use the Cholesky factor of their covariance matrix.
@#include "rbc_common.inc"

shocks;
var eps_z; stderr 0.01;
var eps_g; stderr 0.02;
corr eps_z, eps_g = 0.3;
end;

estimated_params;
root_g_1 , 0.90 , 0, 1;
stderr eps_g, 0.02, 0, 1;
stderr eps_z, 0.01, 0, 1;
corr eps_z, eps_g, 0.3, -1, 1;
end;

matched_irfs;
var log_y; varexo eps_g; periods 1:4; values 0.004; weights 1e5;
var ghat ; varexo eps_g; periods 1:4; values 0.018; weights 1e5;
var y    ; varexo eps_z; periods 2 6; values 0.01, 0.009; weights 1e5, 1e5;
end;

method_of_moments(mom_method = irf_matching, order = 2, pruning, replic = 2, drop = 20, mode_compute = 0, cova_compute = 0, nograph);
