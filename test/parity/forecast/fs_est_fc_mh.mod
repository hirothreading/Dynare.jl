// Forecast fixture model (see README.md).
@#include "fs2000_common.inc"
estimation(datafile='fs2000_data.csv', nobs=192, plot_priors=0, nograph, nodiagnostic, mode_compute=0, mode_file=fs2000_rho005_mode, mh_replic=200, mh_nblocks=1, mh_drop=0.2, mh_jscale=0.3, smoother, consider_all_endogenous, forecast=4);
