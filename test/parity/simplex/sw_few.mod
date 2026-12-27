// Smets and Wouters (2007) with five estimated parameters and 80 observations: a complete search of mode_compute = 8, which
// ends so close to the bound of crhoa that the Hessian isn't finite.
// sw2007_model.inc: ../sw2007/sw2007_common.inc down to its estimated_params block (cut by run_matlab.sh and test_simplex.jl);
// the priors are those of that block. The estimation command is added from est_cases.txt.
@#include "sw2007_model.inc"
estimated_params;
stderr ea,0.4618,0.01,3,INV_GAMMA_PDF,0.1,2;
stderr em,0.2397,0.01,3,INV_GAMMA_PDF,0.1,2;
crhoa,.9676 ,.01,.9999,BETA_PDF,0.5,0.20;
cprobp,0.7813,0.5,0.95,BETA_PDF,0.5,0.10;
crpi,1.7985,1.0,3,NORMAL_PDF,1.5,0.25;
end;
varobs dy dc dinve labobs pinfobs dw robs;
