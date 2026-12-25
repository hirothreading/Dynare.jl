// parity/sw2007_coverage commands fixture model (README.md): Smets and Wouters (2007).
@#include "sw2007_common.inc"

estimation(datafile='usmodel_data.csv', mode_file=usmodel_mode, mode_compute=0, mh_replic=0, plot_priors=0, nograph, nodiagnostic, smoother, forecast=8, conf_sig=0.5) y c dy pinfobs robs;
