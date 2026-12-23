// Posterior graphs fixture model (see README.md): calib_smoother after stoch_simul(nograph) (options_.nograph persists).
@#include "sw2007_common.inc"
stoch_simul(order=1, irf=0, noprint, nograph);
calib_smoother(datafile='usmodel_data.csv', first_obs=1, nobs=60) dy robs y;
