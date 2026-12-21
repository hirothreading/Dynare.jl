// NKM (Dynare 7.2's tests/occbin/filter/NKM_common.inc, from ../occbin_nkm) with the OccBin piecewise
// Kalman filter, a calibrated correlation between epsi and epss, and their standard deviations
// estimated (README.md, case a with OccBin).
@#include "NKM_common.inc"

shocks;
    corr epsi, epss = 0.3;
end;

estimated_params;
    stderr epsi,,,,INV_GAMMA_PDF,1,0.5;
    stderr epss,,,,INV_GAMMA_PDF,1,0.5;
end;

occbin_setup(likelihood_piecewise_kalman_filter);
