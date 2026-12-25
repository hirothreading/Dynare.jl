// parity/sw2007_coverage fixture model (README.md): Smets and Wouters (2007).
@#include "sw2007_common.inc"

estimation(datafile='usmodel_data_missing.csv', mode_file=usmodel_mode, mode_compute=0, mh_replic=0, plot_priors=0, nograph, nodiagnostic, smoother, consider_all_endogenous, filter_step_ahead=[1:2], smoothed_state_uncertainty, smoother_redux);
