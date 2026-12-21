// likelihood_filters fixture model (README.md): fs2000.
@#include "fs2000_common.inc"

estimation(datafile='fs2000_data.csv', nobs=192, mode_compute=0, mode_file=fs2000_rho005_mode, mh_replic=0, plot_priors=0, nograph, nodiagnostic);
