// Shock decomposition graphs fixture model (see README.md): Smets and Wouters (2007) (../sw2007/sw2007_common.inc).
@#include "sw2007_common.inc"
estimation(datafile='usmodel_data.csv', mode_file=usmodel_mode, mode_compute=0, first_obs=1, nobs=60, mh_replic=0, plot_priors=0, nodiagnostic, smoother, consider_all_endogenous, nodisplay);
shock_decomposition y c;
