// Smets and Wouters (2007) with a calibrated covariance of ea and ew and an estimated correlation of em
// and epinf (MATLAB's calibrated_covariances; README.md, part b).
@#include "ps_model.inc"
varobs dy dc dinve labobs pinfobs dw robs;
shocks;
@#include "sw_shocks.inc"
var ea, ew = 0.01;
end;
estimated_params;
@#include "sw_stderr.inc"
corr em, epinf, 0.2, -0.99, 0.99, NORMAL_PDF, 0, 0.3;
end;
