// likelihood_filters fixture model (README.md): fs2000 with missing observations in the first 20 periods only (fs2000_data_missing_early.csv, written by make_fixtures_riccati.m).
@#include "fs2000_common.inc"

estimation(datafile='fs2000_data_missing_early.csv', nobs=192, mode_compute=0, mode_file=fs2000_rho005_mode, mh_replic=0, plot_priors=0, nograph, nodiagnostic);
