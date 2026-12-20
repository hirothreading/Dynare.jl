// Forecast fixture model (see README.md).
@#include "fs2000_common.inc"
shocks;
var gy_obs; stderr 0.002;
var gp_obs; stderr 0.001;
end;

stoch_simul(order=2, irf=0, nograph);
set_dynare_seed(11);
forecast(periods=6, nograph) y c gy_obs;
