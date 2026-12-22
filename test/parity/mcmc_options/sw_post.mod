// MCMC options fixture model, Smets and Wouters (2007) (see README.md): ../sw2007/sw2007_common.inc at the mode of ../mode_file/sw_newrat_mode.mat.
@#include "sw2007_common.inc"
estimation(datafile='usmodel_data.csv', first_obs=1, plot_priors=0, nograph, nodiagnostic, mode_compute=0, mode_file=sw_newrat_mode, mh_replic=40, mh_nblocks=2, mh_jscale=0.3, bayesian_irf, irf=5, moments_varendo, conditional_variance_decomposition=[1 4], contemporaneous_correlation, ar=2, smoother, forecast=4, sub_draws=30) dy pinfobs robs;
