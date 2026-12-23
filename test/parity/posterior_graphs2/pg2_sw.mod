// Posterior graphs fixture model (see README.md): Smets and Wouters (2007), ../sw2007/sw2007_common.inc, at the mode of
// ../mode_file/sw_newrat_mode.mat (the first 100 observations); a short MCMC (2 x 60 draws) and the posterior IRFs, smoother, filtered variables and
// forecasts with their graphs. make_fixtures.m runs it, then variants with load_mh_file, mh_replic=0.
@#include "sw2007_common.inc"
estimation(datafile='usmodel_data.csv', first_obs=1, nobs=100, mode_compute=0, mode_file=sw_newrat_mode, mh_replic=60, mh_nblocks=2, mh_jscale=0.3, nodiagnostic, plot_priors=0, sub_draws=25, mh_conf_sig=0.8, bayesian_irf, irf=6, smoother, filtered_vars, forecast=4) dy robs pinfobs y c pinf r yf w lab;
