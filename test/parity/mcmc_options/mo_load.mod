// MCMC options fixture model (see README.md): fs2000 (../forecast/fs2000_common.inc) at the mode of ../mode_file/fs2000_rho005_mode.mat.
// make_fixtures.m runs it, then runs it again with the number of draws set to 200 and load_mh_file.
@#include "fs2000_common.inc"
estimation(datafile='fs2000_data.csv', nobs=192, plot_priors=0, nograph, nodiagnostic, mode_compute=0, mode_file=fs2000_rho005_mode, mh_replic=300, mh_nblocks=2);
