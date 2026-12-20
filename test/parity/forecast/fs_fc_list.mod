// Forecast fixture model (see README.md).
@#include "fs2000_common.inc"
stoch_simul(order=1, irf=0, nograph);
forecast(periods=8, conf_sig=0.68, nograph) y c gy_obs;
