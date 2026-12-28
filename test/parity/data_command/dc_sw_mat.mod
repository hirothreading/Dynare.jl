// Fixture model of the data command (see README.md): Smets and Wouters (2007), ../sw2007/sw2007_common.inc.
@#include "sw2007_common.inc"
data(file='usmodel_data.mat', last_obs=100Y);
estimation(mode_file=usmodel_mode, mode_compute=0, mh_replic=0, plot_priors=0, nograph, nodiagnostic, smoother, consider_all_endogenous);
