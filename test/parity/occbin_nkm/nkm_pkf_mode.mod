// OccBin estimation parity and benchmark model: piecewise Kalman filter, posterior mode search
// with the default optimizer (mode_compute=5, newrat).
// The model is Dynare 7.2's tests/occbin/filter/NKM_common.inc, unchanged (see README.md).
// Atkinson, Richter and Throckmorton (2019), "The zero lower bound and estimation accuracy",
// Journal of Monetary Economics. Copyright (C) Dynare Team, GPL-3+.
@#include "NKM_common.inc"

occbin_setup(likelihood_piecewise_kalman_filter);
estimation(datafile='nkm_data.csv', nobs=120, first_obs=1, mh_replic=0, plot_priors=0);
