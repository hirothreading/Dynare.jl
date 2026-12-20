// OccBin PKF parity with measurement errors (see README.md): the NKM model of ../occbin_nkm
// (Dynare 7.2's tests/occbin/filter/NKM_common.inc, unchanged) with calibrated measurement errors
// on two of its three observed variables. Atkinson, Richter and Throckmorton (2019), "The zero
// lower bound and estimation accuracy", Journal of Monetary Economics. Copyright (C) Dynare
// Team, GPL-3+.
@#include "NKM_common.inc"

shocks;
    var yg; stderr 0.002;
    var pi; stderr 0.001;
end;

occbin_setup(likelihood_piecewise_kalman_filter);
estimation(datafile='nkm_data.csv', nobs=120, first_obs=1, mode_compute=0, mh_replic=0, plot_priors=0);
