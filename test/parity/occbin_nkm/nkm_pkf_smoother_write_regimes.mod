// OccBin smoother parity model: piecewise Kalman filter (PKF) and its smoother, then occbin_write_regimes(smoother) with and without options.
// The model is Dynare 7.2's tests/occbin/filter/NKM_common.inc, unchanged (see README.md).
// Atkinson, Richter and Throckmorton (2019), "The zero lower bound and estimation accuracy",
// Journal of Monetary Economics. Copyright (C) Dynare Team, GPL-3+.
// Same estimation as nkm_pkf_smoother.mod, with the mode file NKM_mh_mode_saved.mat.
@#include "NKM_common.inc"

occbin_setup(likelihood_piecewise_kalman_filter);
estimation(datafile='nkm_data.csv', mode_file=NKM_mh_mode_saved, mode_compute=0, nobs=120, first_obs=1, mh_replic=0, plot_priors=0, nograph, smoother, consider_all_endogenous, filter_step_ahead=[1:8], smoothed_state_uncertainty);

occbin_write_regimes(smoother);
occbin_write_regimes(smoother, filename=nkm_regimes_named);
occbin_write_regimes(smoother, periods=10, filename=nkm_regimes_periods10);
