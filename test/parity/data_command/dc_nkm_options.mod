// Fixture model of the data command (see README.md): NKM, ../occbin_nkm/NKM_common.inc.
@#include "NKM_common.inc"

occbin_setup(likelihood_piecewise_kalman_filter);
estimation(datafile='nkm_data.csv', first_obs=11, nobs=100, mode_compute=0, mh_replic=0, plot_priors=0, nograph, smoother, consider_all_endogenous);
