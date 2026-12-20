// OccBin smoother parity model: the PKF smoother of nkm_pkf_smoother.mod with an occbin_setup smoother option (variant 'checkahead5'; see README.md, "Smoother options").
// The model is Dynare 7.2's tests/occbin/filter/NKM_common.inc, unchanged (see README.md).
// Atkinson, Richter and Throckmorton (2019), "The zero lower bound and estimation accuracy",
// Journal of Monetary Economics. Copyright (C) Dynare Team, GPL-3+.
// The first estimation command of Dynare 7.2's NKM.mod, with the data from nkm_data.csv and the
// mode file NKM_mh_mode_saved.mat (looked up next to this file).
@#include "NKM_common.inc"

occbin_setup(likelihood_piecewise_kalman_filter, smoother_check_ahead_periods=5);
estimation(datafile='nkm_data.csv', mode_file=NKM_mh_mode_saved, mode_compute=0, nobs=120, first_obs=1, mh_replic=0, plot_priors=0, nograph, smoother, consider_all_endogenous, filter_step_ahead=[1:8], smoothed_state_uncertainty);
