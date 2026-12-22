// MCMC options fixture model, Smets and Wouters (2007) (see README.md): ../sw2007/sw2007_common.inc at the mode of ../mode_file/sw_newrat_mode.mat.
// make_fixtures_sw2007.m runs it, then runs it again with the number of draws set to 40 and load_mh_file.
@#include "sw2007_common.inc"
estimation(datafile='usmodel_data.csv', first_obs=1, plot_priors=0, nograph, nodiagnostic, mode_compute=0, mode_file=sw_newrat_mode, mh_replic=60, mh_nblocks=2, mh_jscale=0.3);
