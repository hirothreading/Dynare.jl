// likelihood_filters fixture model (README.md): fs2000 with missing observations (fs2000_data_missing.csv, written by make_fixtures.m).
@#include "fs2000_common.inc"

estimation(datafile='fs2000_data_missing.csv', nobs=192, mode_compute=0, mode_file=fs2000_rho005_mode, mh_replic=0, plot_priors=0, nograph, nodiagnostic);
