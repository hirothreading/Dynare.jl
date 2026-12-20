// MCMC parity model: NKM with the OccBin piecewise Kalman filter (see README.md). The model is
// Dynare 7.2's tests/occbin/filter/NKM_common.inc, unchanged (copied in ../occbin_nkm).
// Atkinson, Richter and Throckmorton (2019), "The zero lower bound and estimation accuracy",
// Journal of Monetary Economics. Copyright (C) Dynare Team, GPL-3+.
// The mode file nkm_mcmc_mode.mat (MATLAB's newrat end point; its Hessian is not used, as the
// proposal covariance comes from the prior variances) is written by make_fixtures.m from
// ../occbin_nkm/fixtures_mode.csv. Without a mode file, MATLAB's estimation with mode_compute=0
// only evaluates the posterior (dynare_estimation_1.m).
@#include "NKM_common.inc"

occbin_setup(likelihood_piecewise_kalman_filter);
estimation(datafile='nkm_data.csv', nobs=120, first_obs=1, mode_compute=0, mode_file=nkm_mcmc_mode, mh_replic=500, mh_jscale=0.05, mcmc_jumping_covariance=prior_variance, plot_priors=0, nograph);
