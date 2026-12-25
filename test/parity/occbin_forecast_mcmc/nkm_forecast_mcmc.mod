// Forecasts per posterior draw with OccBin constraints, after an MCMC (see README.md): NKM.
// The model is Dynare 7.2's tests/occbin/filter/NKM_common.inc, unchanged (../occbin_nkm).
// Atkinson, Richter and Throckmorton (2019), "The zero lower bound and estimation accuracy",
// Journal of Monetary Economics. Copyright (C) Dynare Team, GPL-3+.
// One file for all cases: make_fixtures.m and test_occbin_forecast_mcmc.jl write the case's macro
// variables (NOBS, HORIZON, IVF, ME, LIKINIT, REPLIC, SEED) in front of it.
@#include "NKM_common.inc"

@#if ME
// measurement errors, and shocks whose covariance matrix is neither the identity nor diagonal
shocks;
    var epsi; stderr 0.8;
    var epss; stderr 1.3;
    corr epsi, epss = 0.3;
    var yg; stderr 0.002;
    var pi; stderr 0.001;
end;
@#endif

@#if SEED
set_dynare_seed(20261225);
@#endif
@#if IVF
occbin_setup(likelihood_inversion_filter, smoother_inversion_filter);
@#else
occbin_setup(likelihood_piecewise_kalman_filter);
@#endif
@#if REPLIC
estimation(datafile='nkm_data.csv', mode_file=NKM_mh_mode_saved, mode_compute=0, nobs=@{NOBS}, first_obs=1, mh_replic=@{REPLIC}, sub_draws=10, nodiagnostic, plot_priors=0, nograph, lik_init=@{LIKINIT}, smoother, consider_all_endogenous, forecast=@{HORIZON});
@#else
estimation(datafile='nkm_data.csv', mode_file=NKM_mh_mode_saved, mode_compute=0, nobs=@{NOBS}, first_obs=1, mh_replic=0, plot_priors=0, nograph, lik_init=@{LIKINIT}, smoother, consider_all_endogenous);
@#endif
