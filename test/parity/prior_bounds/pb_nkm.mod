// NKM (Dynare 7.2's tests/occbin/filter/NKM_common.inc, from ../occbin_nkm) with the OccBin piecewise Kalman
// filter and generalized priors on the standard deviations and a correlation of two shocks (README.md).
@#include "NKM_common.inc"

estimated_params;
    stderr epsi,1.1,,,INV_GAMMA_PDF,1,0.5,0.2;
    stderr epss,0.9,,,INV_GAMMA2_PDF,1,0.5,0.1;
    corr epsi,epss,0.1,,,BETA_PDF,0,0.3,-1,1;
end;

occbin_setup(likelihood_piecewise_kalman_filter);
