// parity/sw2007_coverage commands fixture model (README.md): Smets and Wouters (2007).
@#include "sw2007_common.inc"

shocks;
var dy; stderr 0.1;
var pinfobs; stderr 0.05;
end;

estimation(datafile='usmodel_data.csv', mode_file=usmodel_mode, mode_compute=0, mh_replic=0, plot_priors=0, nodiagnostic, smoother, forecast=8, conf_sig=0.8) y c dy pinfobs robs;
