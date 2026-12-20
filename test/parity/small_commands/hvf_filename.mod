// small_commands fixture model (see README.md).
@#include "small2_common.inc"
histval_file(filename='hv_nodates.csv', first_obs=3);
stoch_simul(order=1, irf=0, nograph);
forecast(periods=6, nograph);
