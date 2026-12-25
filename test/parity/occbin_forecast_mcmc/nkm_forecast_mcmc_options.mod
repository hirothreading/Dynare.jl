// Forecasts per posterior draw with OccBin constraints, after an MCMC, with other options of the filter and of the smoother
// (see README.md, "Options of the filter and random initial states"): NKM, or NKM with a unit root (RW = 1).
// The models are Dynare 7.2's tests/occbin/filter/NKM_common.inc, unchanged (../occbin_nkm), and its copy with a random walk
// (../occbin_filter_options/nkm_rw.inc). Atkinson, Richter and Throckmorton (2019), "The zero lower bound and estimation
// accuracy", Journal of Monetary Economics. Copyright (C) Dynare Team, GPL-3+.
// One file for all cases: make_fixtures_options.m and test_occbin_forecast_mcmc.jl write the case's macro variables (RW,
// DATA, OPTIONS, REPLIC, SEED) in front of it.
@#if RW
@#include "nkm_rw.inc"
@#else
@#include "NKM_common.inc"
@#endif

@#if SEED
set_dynare_seed(20261225);
@#endif
occbin_setup(likelihood_piecewise_kalman_filter);
@#if REPLIC
estimation(datafile='@{DATA}', mode_file=NKM_mh_mode_saved, mode_compute=0, nobs=60, first_obs=1, mh_replic=@{REPLIC}, sub_draws=10, nodiagnostic, plot_priors=0, nograph, smoother, consider_all_endogenous, forecast=8, @{OPTIONS});
@#else
estimation(datafile='@{DATA}', mode_file=NKM_mh_mode_saved, mode_compute=0, nobs=60, first_obs=1, mh_replic=0, plot_priors=0, nograph, smoother, consider_all_endogenous, @{OPTIONS});
@#endif
