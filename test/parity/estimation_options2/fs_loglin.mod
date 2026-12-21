// estimation_options2 fixture model (see README.md).
@#include "fs2000_gross.inc"

estimation(datafile='fs2000_gross_data.csv', nobs=192, mh_replic=0, plot_priors=0, nograph, nodiagnostic, mode_compute=0, mode_file=fs2000_rho005_mode, smoother, consider_all_endogenous, loglinear, filter_step_ahead=[1:2], filter_covariance, filter_decomposition);
