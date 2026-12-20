// Smets and Wouters (2007): estimation at the mode-file point with Dynare's default filter
// initialisation (lik_init=1, no presample) and the smoother. Model: sw2007_common.inc
// (see README.md). Data: usmodel_data.csv, mode file: usmodel_mode.mat (next to this file).
@#include "sw2007_common.inc"

estimation(datafile='usmodel_data.csv', mode_file=usmodel_mode, mode_compute=0, first_obs=1, mh_replic=0, plot_priors=0, nograph, nodiagnostic, smoother, consider_all_endogenous, filter_step_ahead=[1:4], smoothed_state_uncertainty);
