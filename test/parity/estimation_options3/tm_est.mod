// estimation_options3 fixture model (see README.md).
@#include "tm_common.inc"

varobs y;

estimation(datafile='data.csv', first_obs=2, mode_compute=0, mh_replic=0, plot_priors=0, nograph, nodiagnostic, smoother, consider_all_endogenous, diffuse_filter, filtered_vars, filter_step_ahead=[1:3]);
