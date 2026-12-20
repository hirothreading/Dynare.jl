// OccBin PKF smoother with missing observations (see README.md): nkm_pkf_missing.mod with the
// smoother options of ../occbin_nkm/nkm_pkf_smoother.mod, at the mode-file point of
// nkm_mode_file_point.csv (mode file nkm_pkf_missing_mode.mat, written by make_smoother_fixtures.m).
// The model is Dynare 7.2's tests/occbin/filter/NKM_common.inc, unchanged (see README.md).
// Atkinson, Richter and Throckmorton (2019), "The zero lower bound and estimation accuracy",
// Journal of Monetary Economics. Copyright (C) Dynare Team, GPL-3+.
@#include "NKM_common.inc"

occbin_setup(likelihood_piecewise_kalman_filter);
estimation(datafile='nkm_data_missing.csv', mode_file=nkm_pkf_missing_mode, mode_compute=0, nobs=120, first_obs=1, mh_replic=0, plot_priors=0, nograph, smoother, consider_all_endogenous, filter_step_ahead=[1:4], smoothed_state_uncertainty);
