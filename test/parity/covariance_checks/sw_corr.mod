// Smets and Wouters (2007) with the correlations of three shocks estimated (README.md, part b).
@#include "ps_model.inc"
varobs dy dc dinve labobs pinfobs dw robs;
shocks;
@#include "sw_shocks.inc"
end;
estimated_params;
@#include "sw_stderr.inc"
corr ea, eb, 0.1, -0.99, 0.99, NORMAL_PDF, 0, 0.3;
corr ea, eg, 0.1, -0.99, 0.99, NORMAL_PDF, 0, 0.3;
corr eb, eg, 0.1, -0.99, 0.99, NORMAL_PDF, 0, 0.3;
end;
