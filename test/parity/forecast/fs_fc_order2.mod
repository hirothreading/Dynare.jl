// Forecast fixture model (see README.md).
@#include "fs2000_common.inc"
stoch_simul(order=2, irf=0, nograph);
set_dynare_seed(11);
forecast(periods=6, nograph) y c gy_obs;
