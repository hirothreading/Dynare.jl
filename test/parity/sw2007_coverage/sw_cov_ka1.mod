// parity/sw2007_coverage fixture model (README.md): Smets and Wouters (2007).
@#include "sw2007_common.inc"

estimation(datafile='usmodel_data.csv', mode_file=usmodel_mode, mode_compute=0, mh_replic=0, plot_priors=0, nograph, nodiagnostic, kalman_algo=1, use_univariate_filters_if_singularity_is_detected=0, smoother, consider_all_endogenous, filter_step_ahead=[1:2]);
