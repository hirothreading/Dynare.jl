// Fixture model of the data command (see README.md): NKM, ../occbin_nkm/NKM_common.inc.
@#include "NKM_common.inc"

occbin_setup(likelihood_piecewise_kalman_filter);
data(file='nkm_dseries.m', first_obs=1951Q3, last_obs=1976Q2);
estimation(mode_compute=0, mh_replic=0, plot_priors=0, nograph, smoother, consider_all_endogenous);
