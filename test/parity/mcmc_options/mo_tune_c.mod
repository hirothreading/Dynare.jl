// MCMC options fixture model (see README.md): fs2000 (../forecast/fs2000_common.inc) at the mode of ../mode_file/fs2000_rho005_mode.mat.
@#include "fs2000_common.inc"
estimation(datafile='fs2000_data.csv', nobs=192, plot_priors=0, nograph, nodiagnostic, mode_compute=0, mode_file=fs2000_rho005_mode, mh_replic=20, mh_nblocks=1, mh_tune_jscale, mh_tune_guess=30);
