// Smets and Wouters (2007): the estimation options of the original Smets_Wouters_2007_45.mod
// (presample=4, lik_init=2, prefilter=0), at the mode-file point, with the smoother and the shock
// decomposition of y. Model: sw2007_common.inc (see README.md). Data: usmodel_data.csv, mode
// file: usmodel_mode.mat (next to this file).
@#include "sw2007_common.inc"

estimation(datafile='usmodel_data.csv', mode_file=usmodel_mode, mode_compute=0, first_obs=1, presample=4, lik_init=2, prefilter=0, mh_replic=0, mh_nblocks=2, mh_jscale=0.20, mh_drop=0.2, nograph, nodiagnostic, smoother, consider_all_endogenous);

shock_decomposition y;
