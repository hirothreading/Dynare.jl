// MCMC convergence diagnostics fixture model, Smets and Wouters (2007) (see README.md): two chains of 300 draws,
// too few for any diagnostic but the inefficiency factors.
@#include "sw2007_common.inc"
estimation(datafile='usmodel_data.csv', first_obs=1, plot_priors=0, mode_compute=0, mode_file=sw_newrat_mode, mh_replic=300, mh_nblocks=2, mh_jscale=0.3);
