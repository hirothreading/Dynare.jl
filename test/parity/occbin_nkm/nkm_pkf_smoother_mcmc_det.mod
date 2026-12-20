// OccBin smoother after an MCMC on NKM: PKF, without smoothed_state_uncertainty.
// The model is Dynare 7.2's tests/occbin/filter/NKM_common.inc, unchanged (see README.md).
// Atkinson, Richter and Throckmorton (2019), "The zero lower bound and estimation accuracy",
// Journal of Monetary Economics. Copyright (C) Dynare Team, GPL-3+.
// PKF, as nkm_pkf_smoother_mcmc.mod but without smoothed_state_uncertainty (so the smoother of each draw is deterministic: with that option MATLAB re-draws the initial state from the smoothed distribution with randn), mh_replic=50 as in the third (PKF) and the last (IVF) estimation commands of Dynare 7.2's NKM.mod;
// the random number generator is seeded so that the MATLAB fixtures can be regenerated (the posterior
// draws are stored in the fixtures; MATLAB's and Julia's generators differ).
@#include "NKM_common.inc"

set_dynare_seed(20261220);
occbin_setup(likelihood_piecewise_kalman_filter);
estimation(datafile='nkm_data.csv', mode_file=NKM_mh_mode_saved, mode_compute=0, nobs=120, first_obs=1, mh_replic=50, plot_priors=0, nograph, smoother, consider_all_endogenous, filter_step_ahead=[1:8]);
