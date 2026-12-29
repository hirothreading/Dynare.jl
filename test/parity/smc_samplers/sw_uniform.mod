// Smets and Wouters (2007) with four estimated parameters (sw_four.mod), uniform priors: MATLAB draws from them with rand, so that the draws of the prior too can be reproduced.
// The estimation command is added from cases.txt.
@#include "sw2007_model.inc"
estimated_params;
stderr ea,0.4618,UNIFORM_PDF,,,0.2,1;
stderr em,0.2397,UNIFORM_PDF,,,0.1,0.6;
cprobp,0.7813,UNIFORM_PDF,,,0.55,0.9;
crpi,1.7985,UNIFORM_PDF,,,1.1,2.8;
end;
varobs dy dc dinve labobs pinfobs dw robs;
