// Smets and Wouters (2007) with correlations of shocks and of measurement errors estimated (README.md, part b).
@#include "ps_model.inc"
varobs dy dc dinve labobs pinfobs dw robs;
shocks;
@#include "sw_shocks.inc"
var dy; stderr 0.1;
var dc; stderr 0.1;
var dinve; stderr 0.1;
end;
estimated_params;
@#include "sw_stderr.inc"
stderr dy, 0.1, 0.001, 3, INV_GAMMA_PDF, 0.1, 2;
stderr dc, 0.1, 0.001, 3, INV_GAMMA_PDF, 0.1, 2;
stderr dinve, 0.1, 0.001, 3, INV_GAMMA_PDF, 0.1, 2;
corr ea, eb, 0.1, -0.99, 0.99, NORMAL_PDF, 0, 0.3;
corr ea, eg, 0.1, -0.99, 0.99, NORMAL_PDF, 0, 0.3;
corr eb, eg, 0.1, -0.99, 0.99, NORMAL_PDF, 0, 0.3;
corr dy, dc, 0.1, -0.99, 0.99, NORMAL_PDF, 0, 0.3;
corr dy, dinve, 0.1, -0.99, 0.99, NORMAL_PDF, 0, 0.3;
corr dc, dinve, 0.1, -0.99, 0.99, NORMAL_PDF, 0, 0.3;
end;
