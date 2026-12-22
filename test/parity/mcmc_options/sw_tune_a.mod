// MCMC options fixture model, Smets and Wouters (2007) (see README.md): ../sw2007/sw2007_common.inc at the mode of ../mode_file/sw_newrat_mode.mat.
@#include "sw2007_common.inc"
estimation(datafile='usmodel_data.csv', first_obs=1, plot_priors=0, nograph, nodiagnostic, mode_compute=0, mode_file=sw_newrat_mode, mh_replic=20, mh_nblocks=1, mh_tune_jscale=0.3, mh_tune_guess=0.3);
