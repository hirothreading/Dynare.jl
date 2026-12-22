// MCMC options fixture model, Smets and Wouters (2007) (see README.md): ../sw2007/sw2007_common.inc at the mode of ../mode_file/sw_newrat_mode.mat.
@#include "sw2007_common.inc"
estimation(datafile='usmodel_data.csv', first_obs=1, plot_priors=0, nograph, nodiagnostic, mode_compute=0, mode_file=sw_newrat_mode, mh_replic=40, mh_nblocks=1, mh_jscale=0.3, mh_drop=0.25, mh_conf_sig=0.8, bayesian_irf, relative_irf, irf_shocks=(em), irf=5, forecast=3) y pinf r;
