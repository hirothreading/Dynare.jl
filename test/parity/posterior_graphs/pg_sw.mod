// Posterior graphs fixture model, Smets and Wouters (2007) (see README.md): ../sw2007/sw2007_common.inc at the
// mode of ../mode_file/sw_newrat_mode.mat, a short MCMC (2 x 500 draws). make_fixtures.m runs it, then runs it
// again with load_mh_file, mh_replic=0 and the graph options of each variant.
@#include "sw2007_common.inc"
estimation(datafile='usmodel_data.csv', first_obs=1, mode_compute=0, mode_file=sw_newrat_mode, mh_replic=500, mh_nblocks=2, mh_jscale=0.3, nodiagnostic);
