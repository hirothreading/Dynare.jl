// Shock decomposition fixture model (see README.md); the model and the data are in the included files.
@#include "sw2007_common.inc"
estimation(datafile='usmodel_data.csv', mode_file=usmodel_mode, mode_compute=0, first_obs=1, presample=4, lik_init=2, prefilter=0, mh_replic=0, mh_nblocks=2, mh_jscale=0.20, mh_drop=0.2, nograph, nodiagnostic, smoother, consider_all_endogenous);
realtime_shock_decomposition(parameter_set=posterior_mode, nobs=40, forecast=4, save_realtime=[34 40], fast_realtime=[30:40], nograph) y c;
