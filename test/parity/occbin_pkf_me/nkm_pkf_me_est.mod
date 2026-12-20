// OccBin PKF parity with an estimated measurement error (see README.md).
@#include "NKM_common_me_est.inc"

occbin_setup(likelihood_piecewise_kalman_filter);
estimation(datafile='nkm_data.csv', nobs=120, first_obs=1, mode_compute=0, mh_replic=0, plot_priors=0);
