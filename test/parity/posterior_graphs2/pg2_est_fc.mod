// Posterior graphs fixture model (see README.md): the forecast option of estimation without MCMC (Smets and Wouters
// (2007) at the mode of ../mode_file/sw_newrat_mode.mat).
@#include "sw2007_common.inc"
estimation(datafile='usmodel_data.csv', first_obs=1, mode_compute=0, mode_file=sw_newrat_mode, mh_replic=0, plot_priors=0, smoother, forecast=4) dy robs y;
