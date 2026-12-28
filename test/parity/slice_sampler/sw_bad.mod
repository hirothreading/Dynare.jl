// Smets and Wouters (2007) with four estimated parameters (sw_four.mod), a prior of crpi centred where the model has no unique solution: the chain starts at a point without posterior.
// The estimation command is added from cases.txt.
@#include "sw2007_model.inc"
estimated_params;
stderr ea,0.4618,0.01,3,INV_GAMMA_PDF,0.1,2;
stderr em,0.2397,0.01,3,INV_GAMMA_PDF,0.1,2;
cprobp,0.7813,0.5,0.95,BETA_PDF,0.5,0.10;
crpi,1.7985,0.2,3,NORMAL_PDF,0.7,0.4;
end;
varobs dy dc dinve labobs pinfobs dw robs;
