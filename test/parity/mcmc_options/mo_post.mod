// MCMC options fixture model (see README.md): fs2000 (../forecast/fs2000_common.inc) at the mode of ../mode_file/fs2000_rho005_mode.mat.
@#include "fs2000_common.inc"
estimation(datafile='fs2000_data.csv', nobs=192, plot_priors=0, nograph, nodiagnostic, mode_compute=0, mode_file=fs2000_rho005_mode, mh_replic=300, mh_nblocks=2, bayesian_irf, irf=8, moments_varendo, conditional_variance_decomposition=[1 4], contemporaneous_correlation, ar=2, smoother, forecast=5, sub_draws=60) gy_obs gp_obs c y R;
