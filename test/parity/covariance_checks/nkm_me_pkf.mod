// NKM (../occbin_nkm/NKM_common.inc) with measurement errors on its three observed variables, their
// correlations estimated, and the OccBin piecewise Kalman filter (README.md, part b).
@#include "NKM_common.inc"
shocks;
var yg; stderr 0.001;
var inom; stderr 0.001;
var pi; stderr 0.001;
end;
estimated_params;
corr yg, inom, 0.1, -0.99, 0.99, NORMAL_PDF, 0, 0.3;
corr yg, pi, 0.1, -0.99, 0.99, NORMAL_PDF, 0, 0.3;
corr inom, pi, 0.1, -0.99, 0.99, NORMAL_PDF, 0, 0.3;
end;
occbin_setup(likelihood_piecewise_kalman_filter);
