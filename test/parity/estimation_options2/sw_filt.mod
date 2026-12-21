// estimation_options2 fixture model (see README.md).
@#include "sw2007_common.inc"

estimation(datafile='usmodel_data.csv', first_obs=1, mh_replic=0, plot_priors=0, nograph, nodiagnostic, mode_compute=0, smoother, consider_all_endogenous, mode_file=usmodel_mode, filtered_vars, filter_step_ahead=[1:2], filter_covariance, filter_decomposition);
