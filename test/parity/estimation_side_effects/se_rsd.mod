// realtime_shock_decomposition at the prior mean between the estimation and stoch_simul. See README.md.
@#include "sw2007_common.inc"
estimation(datafile='usmodel_data.csv', mode_file=usmodel_mode, mode_compute=0, first_obs=1, mh_replic=0, plot_priors=0, nograph, nodiagnostic, smoother, consider_all_endogenous);
realtime_shock_decomposition(parameter_set=prior_mean) y;
stoch_simul(order=1, irf=10, periods=0, nograph, nomoments, nofunctions);
