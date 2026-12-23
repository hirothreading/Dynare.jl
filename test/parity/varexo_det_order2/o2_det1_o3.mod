// o2_det1 at order 3 (k_order_solver): MATLAB's k_order_perturbation fails (DYNARE_BUGS.md #959).
@#include "o2_common.inc"
stoch_simul(order=3, irf=0, nograph);
