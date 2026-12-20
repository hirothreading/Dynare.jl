// Forecast fixture model (see README.md).
@#include "sw2007_common.inc"
estimation(datafile='usmodel_data.csv', mode_file=usmodel_mode, mode_compute=0, first_obs=1, presample=4, lik_init=2, prefilter=0, mh_replic=0, nograph, nodiagnostic, smoother, consider_all_endogenous, forecast=8);
