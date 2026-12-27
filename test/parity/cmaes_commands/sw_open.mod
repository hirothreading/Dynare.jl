// Smets and Wouters (2007) with four estimated parameters without bounds of their own (sw_four.mod of ../simplex has them): those of
// the priors, infinite for three of them, where the initial standard deviation of CMA-ES is 0.01. crpi starts at 1.05: many
// points of the search have no solution.
// sw2007_model.inc: ../sw2007/sw2007_common.inc down to its estimated_params block (cut by run_matlab.sh and test_cmaes_commands.jl).
// The estimation command is added from est_cases.txt.
@#include "sw2007_model.inc"
estimated_params;
stderr ea,0.4618,INV_GAMMA_PDF,0.1,2;
stderr em,0.2397,INV_GAMMA_PDF,0.1,2;
cprobp,0.7813,BETA_PDF,0.5,0.10;
crpi,1.05,NORMAL_PDF,1.5,0.25;
end;
varobs dy dc dinve labobs pinfobs dw robs;
