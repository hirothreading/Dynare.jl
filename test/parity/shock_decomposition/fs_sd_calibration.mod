// Shock decomposition fixture model (see README.md); the model and the data are in the included files.
@#include "fs2000_common.inc"
shock_decomposition(parameter_set=calibration, datafile='fs2000_data.csv', first_obs=1, nobs=100, nograph) y;
