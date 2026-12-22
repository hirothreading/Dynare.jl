// OccBin estimation parity and benchmark model: inversion filter.
// The model is Dynare 7.2's tests/occbin/filter/NKM_common.inc, unchanged (see README.md).
// Atkinson, Richter and Throckmorton (2019), "The zero lower bound and estimation accuracy",
// Journal of Monetary Economics. Copyright (C) Dynare Team, GPL-3+.
@#include "NKM_common.inc"

occbin_setup(likelihood_inversion_filter);
estimated_params_init;
varphip, 115.59722659784724;
phipi, 1.6989497442138735;
phiy, 1.1791762424008971;
h, 0.7700133222728679;
rhos, 0.81996086861768769;
rhoi, 0.9033893369602507;
sigz, 0.0043308145175213076;
sigs, 0.0044046246159426409;
sigi, 0.0027304424408678791;
end;
estimation(datafile='nkm_data.csv', nobs=120, first_obs=1, mode_compute=5, mh_replic=0, plot_priors=0, nograph);
