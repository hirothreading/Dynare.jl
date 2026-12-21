// likelihood_filters fixture model (README.md): Smets and Wouters (2007).
@#include "sw2007_common.inc"

estimation(datafile='usmodel_data.csv', first_obs=1, mode_compute=0, mode_file=usmodel_mode, mh_replic=0, plot_priors=0, nograph, nodiagnostic);
