// as se_sd.mod, with forecast (which uses the existing decision rule) instead of stoch_simul. See README.md.
@#include "sw2007_common.inc"
estimation(datafile='usmodel_data.csv', mode_file=usmodel_mode, mode_compute=0, first_obs=1, mh_replic=0, plot_priors=0, nograph, nodiagnostic, smoother, consider_all_endogenous);
shock_decomposition(parameter_set=prior_mean) y;
forecast(periods=8);
