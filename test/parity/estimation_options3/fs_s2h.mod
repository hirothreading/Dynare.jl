// estimation_options3 fixture model (see README.md).
@#include "fs2000_common.inc"



estimation(datafile='fs2000_data.csv', nobs=192, mh_replic=0, plot_priors=0, nograph, nodiagnostic, mode_compute=0, mode_file=fs2000_rho005_mode, smoother, consider_all_endogenous);

smoother2histval(period=42, outfile=fs_hv_42);
smoother2histval(invars=(k c e_a), outvars=(c k e_a), outfile=fs_hv_swap);
smoother2histval(outfile=fs_hv_last);
histval_file(datafile='fs_hv_42.mat');
