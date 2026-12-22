// MCMC convergence diagnostics fixture model, Smets and Wouters (2007) (see README.md): ../sw2007/sw2007_common.inc
// at the mode of ../mode_file/sw_newrat_mode.mat, two chains of 2100 draws (more than the 2000 that
// mcmc_diagnostics.m needs for the Geweke, Raftery-Lewis and Brooks-Gelman diagnostics).
@#include "sw2007_common.inc"
estimation(datafile='usmodel_data.csv', first_obs=1, plot_priors=0, mode_compute=0, mode_file=sw_newrat_mode, mh_replic=2100, mh_nblocks=2, mh_jscale=0.3, raftery_lewis_diagnostics);
