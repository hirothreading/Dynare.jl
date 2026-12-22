// MCMC convergence diagnostics fixture model, Smets and Wouters (2007) (see README.md): one chain of 2100 draws
// (Geweke and Raftery-Lewis; no Brooks-Gelman with one chain). make_fixtures.m sets MATLAB's
// MaxNumberOfBytes so that the chain takes three files of at most 800 draws.
@#include "sw2007_common.inc"
estimation(datafile='usmodel_data.csv', first_obs=1, plot_priors=0, mode_compute=0, mode_file=sw_newrat_mode, mh_replic=2100, mh_nblocks=1, mh_jscale=0.3, raftery_lewis_diagnostics);
