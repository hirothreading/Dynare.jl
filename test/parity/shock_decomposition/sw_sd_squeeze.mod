// Shock decomposition fixture model (see README.md); the model and the data are in the included files.
@#include "sw2007_common.inc"
estimation(datafile='usmodel_data.csv', mode_file=usmodel_mode, mode_compute=0, first_obs=1, mh_replic=0, plot_priors=0, nograph, nodiagnostic, smoother, consider_all_endogenous);
shock_decomposition(parameter_set=posterior_mode, nobs=60, nograph) y c;
plot_shock_decomposition(nograph) y c;
squeeze_shock_decomposition;
