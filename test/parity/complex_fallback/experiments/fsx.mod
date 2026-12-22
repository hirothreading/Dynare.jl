@#include "fs2000_common.inc"
verbatim;
options_.riccati_tol = -1;
end;
estimation(datafile='fs2000_data.csv', nobs=192, mh_replic=0, plot_priors=0, nograph, nodiagnostic, mode_compute=0, mode_file=fs2000_rho005_mode);
