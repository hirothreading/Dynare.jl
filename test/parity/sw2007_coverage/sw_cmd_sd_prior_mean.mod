// parity/sw2007_coverage commands fixture model (README.md): Smets and Wouters (2007).
@#include "sw2007_common.inc"

shock_decomposition(parameter_set=prior_mean, datafile='usmodel_data.csv', first_obs=1, nobs=100, nograph) y c pinf;
