// MCMC options fixture model (see README.md): fs2000 (../forecast/fs2000_common.inc) at the mode of ../mode_file/fs2000_rho005_mode.mat.
@#include "fs2000_common.inc"
estimation(datafile='fs2000_data.csv', nobs=192, plot_priors=0, nograph, nodiagnostic, mode_compute=0, mode_file=fs2000_rho005_mode, mh_replic=200, mh_nblocks=1, mh_drop=0.2, mh_conf_sig=0.8, bayesian_irf, relative_irf, irf_shocks=(e_m), irf=6, forecast=3, consider_all_endogenous);
