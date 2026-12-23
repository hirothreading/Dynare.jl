// Posterior graphs fixture model (see README.md): the forecast command after stoch_simul(nograph) (options_.nograph persists).
@#include "sw2007_common.inc"
stoch_simul(order=1, irf=0, noprint, nograph);
forecast(periods=6) dy y;
