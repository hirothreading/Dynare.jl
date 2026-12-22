// A short MCMC of nkm_pkf.mod (the PKF likelihood), only to check which posterior_sampler_core.m
// MATLAB runs (make_fixtures.m, stock_switch_check.txt). The model is Dynare 7.2's
// tests/occbin/filter/NKM_common.inc, unchanged (../occbin_nkm/README.md). Copyright (C) Dynare
// Team, GPL-3+.
@#include "NKM_common.inc"

occbin_setup(likelihood_piecewise_kalman_filter);
estimation(datafile='nkm_data.csv', nobs=120, first_obs=1, mode_file=NKM_mh_mode_saved, mode_compute=0, mh_replic=10, mh_nblocks=1, plot_priors=0, nograph, nodiagnostic);
