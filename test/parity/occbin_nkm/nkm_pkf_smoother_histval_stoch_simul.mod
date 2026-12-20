// OccBin smoother parity model: piecewise Kalman filter (PKF) and its smoother, then smoother2histval(period=42) and a stoch_simul (which starts from M_.endo_histval).
// The model is Dynare 7.2's tests/occbin/filter/NKM_common.inc, unchanged (see README.md).
// Atkinson, Richter and Throckmorton (2019), "The zero lower bound and estimation accuracy",
// Journal of Monetary Economics. Copyright (C) Dynare Team, GPL-3+.
// Same estimation as nkm_pkf_smoother.mod, with the mode file NKM_mh_mode_saved.mat.
@#include "NKM_common.inc"

occbin_setup(likelihood_piecewise_kalman_filter);
estimation(datafile='nkm_data.csv', mode_file=NKM_mh_mode_saved, mode_compute=0, nobs=120, first_obs=1, mh_replic=0, plot_priors=0, nograph, smoother, consider_all_endogenous, filter_step_ahead=[1:8], smoothed_state_uncertainty);

smoother2histval(period=42);
stoch_simul(order=1, periods=20, drop=0, irf=0, nograph, nomoments);
