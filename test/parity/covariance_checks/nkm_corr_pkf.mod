// NKM (../occbin_nkm/NKM_common.inc, Dynare 7.2's tests/occbin/filter) with the correlations of its three
// shocks estimated, OccBin likelihood: occbin_setup(likelihood_piecewise_kalman_filter) (README.md, part b).
@#include "NKM_common.inc"
estimated_params;
corr epsg, epsi, 0.1, -0.99, 0.99, NORMAL_PDF, 0, 0.3;
corr epsg, epss, 0.1, -0.99, 0.99, NORMAL_PDF, 0, 0.3;
corr epsi, epss, 0.1, -0.99, 0.99, NORMAL_PDF, 0, 0.3;
end;
occbin_setup(likelihood_piecewise_kalman_filter);
