// OccBin PKF smoother with an estimated measurement error on yg (see README.md): nkm_pkf_me_est.mod
// with the smoother options, at the mode-file point of nkm_mode_file_point.csv with the measurement
// error at 0.002 (mode file nkm_pkf_me_est_mode.mat, written by make_smoother_fixtures.m; the
// measurement error comes first in the parameter vector).
@#include "NKM_common_me_est.inc"

occbin_setup(likelihood_piecewise_kalman_filter);
estimation(datafile='nkm_data.csv', mode_file=nkm_pkf_me_est_mode, mode_compute=0, nobs=120, first_obs=1, mh_replic=0, plot_priors=0, nograph, smoother, consider_all_endogenous, filter_step_ahead=[1:4], smoothed_state_uncertainty);
