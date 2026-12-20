// Shock decomposition fixture model (see README.md); the model and the data are in the included files.
@#include "sw2007_common.inc"
shock_decomposition(parameter_set=calibration, datafile='usmodel_data.csv', first_obs=1, nobs=60, nograph) y c;
