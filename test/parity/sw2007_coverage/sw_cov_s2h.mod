// parity/sw2007_coverage fixture model (README.md): Smets and Wouters (2007).
@#include "sw2007_common.inc"

estimation(datafile='usmodel_data.csv', mode_file=usmodel_mode, mode_compute=0, mh_replic=0, plot_priors=0, nograph, nodiagnostic, smoother, consider_all_endogenous);
smoother2histval(period=100, outfile=sw_cov_hv);
histval_file(datafile='sw_cov_hv.mat');
forecast(periods=8, nograph) y c pinf lab dy pinfobs robs;
