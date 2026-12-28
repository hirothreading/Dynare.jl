// Smets and Wouters (2007) with four estimated parameters (sw_four.mod), the bounds of estimated_params cut the priors: the prior mean and mode of crpi (1.5) are below its bounds, so that the chain starts
// outside them, and the upper bound of cprobp is where the likelihood would put it.
// The estimation command is added from cases.txt.
@#include "sw2007_model.inc"
estimated_params;
stderr ea,0.4618,0.01,3,INV_GAMMA_PDF,0.1,2;
stderr em,0.2397,0.01,3,INV_GAMMA_PDF,0.1,2;
cprobp,0.70,0.5,0.72,BETA_PDF,0.5,0.10;
crpi,1.7985,1.6,3,NORMAL_PDF,1.5,0.25;
end;
varobs dy dc dinve labobs pinfobs dw robs;
