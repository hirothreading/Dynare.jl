// small_commands fixture model (see README.md).
@#include "small2_common.inc"
histval_file(datafile='hv_missing.csv', first_obs=1);
stoch_simul(order=1, irf=0, nograph);
forecast(periods=6, nograph);
