// Smets and Wouters (2007) with one estimated parameter: SolvOpt refuses it.
// sw2007_model.inc: ../sw2007/sw2007_common.inc down to its estimated_params block (cut by run_matlab.sh and test_solvopt.jl);
// the prior is that of that block. The estimation command is added from est_cases.txt.
@#include "sw2007_model.inc"
estimated_params;
crpi,1.7985,1.0,3,NORMAL_PDF,1.5,0.25;
end;
varobs dy dc dinve labobs pinfobs dw robs;
