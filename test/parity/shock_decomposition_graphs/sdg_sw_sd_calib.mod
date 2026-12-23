// Shock decomposition graphs fixture model (see README.md): Smets and Wouters (2007) (../sw2007/sw2007_common.inc).
@#include "sw2007_common.inc"
stoch_simul(order=1, irf=0, noprint);
shock_decomposition(parameter_set=calibration, datafile='usmodel_data.csv', first_obs=1, nobs=60, nograph) y c;
