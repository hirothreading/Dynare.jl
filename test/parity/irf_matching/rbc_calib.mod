// The starting values from the calibration (estimated_params_init(use_calibration)): a parameter, a standard deviation and a correlation
// without initial value, and one with an initial value of its own, which counts. No search.
@#include "rbc_common.inc"

shocks;
var eps_z; stderr 0.7;
var eps_g; stderr 1.2;
corr eps_z, eps_g = -0.25;
end;

estimated_params;
root_g_1 , , 0, 1;
root_g_2 , 0.05, 0, 1;
stderr eps_g, , 0, 10;
corr eps_z, eps_g, , -1, 1;
end;
estimated_params_init(use_calibration);
end;

matched_irfs;
var log_y; varexo eps_g; periods 1:4; values 0.25; weights 10;
var ghat ; varexo eps_g; periods 1:4; values 1.1; weights 20;
end;

method_of_moments(mom_method = irf_matching, mode_compute = 0, cova_compute = 0, nograph);
