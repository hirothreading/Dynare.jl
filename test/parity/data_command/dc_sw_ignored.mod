// Fixture model of the data command (see README.md): Smets and Wouters (2007), ../sw2007/sw2007_common.inc.
@#include "sw2007_common.inc"
// the options first_obs and nobs of the commands after data don't change the sample
data(file=usmodel_dated, first_obs=1965Q1);
estimation(first_obs=3, nobs=40, mode_file=usmodel_mode, mode_compute=0, mh_replic=0, plot_priors=0, nograph, nodiagnostic, smoother, consider_all_endogenous);
shock_decomposition(nobs=60, nograph) y c;
