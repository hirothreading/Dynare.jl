// Forecast fixture model (see README.md).
@#include "sw2007_common.inc"
stoch_simul(order=1, irf=0, nograph);
forecast(periods=8, nograph) y c pinf;
