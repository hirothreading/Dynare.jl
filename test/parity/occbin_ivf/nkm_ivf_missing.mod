// OccBin IVF parity with missing observations (see README.md): nkm_ivf.mod of ../occbin_nkm with
// gaps in the data (nkm_data_missing_ivf.csv; no period without any observation).
// OccBin estimation parity and benchmark model: inversion filter.
// The model is Dynare 7.2's tests/occbin/filter/NKM_common.inc, unchanged (see README.md).
// Atkinson, Richter and Throckmorton (2019), "The zero lower bound and estimation accuracy",
// Journal of Monetary Economics. Copyright (C) Dynare Team, GPL-3+.
@#include "NKM_common.inc"

occbin_setup(likelihood_inversion_filter);
estimation(datafile='nkm_data_missing_ivf.csv', nobs=120, first_obs=1, mode_compute=0, mh_replic=0, plot_priors=0);
