// Conditional forecast fixture model (see README.md).
@#include "fs2000_common.inc"
stoch_simul(order=1, irf=0, nograph);
conditional_forecast_paths;
var gy_obs;
periods 1:3;
values 0.01;
var gp_obs;
periods 1:2;
values 0.02;
end;

set_dynare_seed(5);
conditional_forecast(parameter_set=calibration, controlled_varexo=(e_a, e_m), periods=8, replic=50, conf_sig=0.8);
