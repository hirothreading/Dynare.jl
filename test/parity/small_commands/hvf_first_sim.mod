// small_commands fixture model (see README.md).
@#include "small2_common.inc"
histval_file(datafile='hv_nodates.csv', first_simulation_period=5);
stoch_simul(order=1, irf=0, nograph);
forecast(periods=6, nograph);
