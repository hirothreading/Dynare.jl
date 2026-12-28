// The model of ../occbin_nkm/nkm_pkf.mod (piecewise Kalman filter) at the mode file of Dynare 7.2's test
// (NKM_mh_mode_saved.mat), and its comparison with the linear model.
@#include "NKM_common.inc"
occbin_setup(likelihood_piecewise_kalman_filter);
estimation(datafile='nkm_data.csv', nobs=120, first_obs=1, mode_file=NKM_mh_mode_saved, mode_compute=0, mh_replic=0, plot_priors=0, nograph);
model_comparison nkm_linear nkm_occbin;
