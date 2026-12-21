// estimation_options2 fixture model (see README.md).
@#include "fs2000_common.inc"

estimation(datafile='fs2000_data.csv', nobs=192, mh_replic=0, plot_priors=0, nograph, nodiagnostic, mode_compute=0, mode_file=fs2000_rho005_mode, smoother, consider_all_endogenous, mode_check, mode_check_neighbourhood_size=0.2, mode_check_symmetric_plots=0, mode_check_number_of_points=15);
