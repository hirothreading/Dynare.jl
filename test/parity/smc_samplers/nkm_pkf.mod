// Dynare 7.2's NKM with the piecewise Kalman filter: nkm_model.inc is ../occbin_nkm/NKM_common.inc down to its estimated_params block (cut by run_matlab.sh and
// test_smc_samplers.jl). The priors have the means of that block and standard deviations four times smaller: the piecewise Kalman filter is ill conditioned at draws far in
// the tails of its wide priors. The estimation command is added from cases.txt.
@#include "nkm_model.inc"
estimated_params;
varphip,,0,inf,NORMAL_PDF,100,6.25;
phipi,,,,NORMAL_PDF,2,0.0625;
phiy,,0,inf,NORMAL_PDF,0.5,0.0625;
h,,,,BETA_PDF,0.8,0.025;
rhos,,,,BETA_PDF,0.8,0.025;
rhoi,,,,BETA_PDF,0.8,0.025;
sigz,,,,INV_GAMMA_PDF,0.005,0.00125;
sigs,,,,INV_GAMMA_PDF,0.005,0.00125;
sigi,,,,INV_GAMMA_PDF,0.002,0.0005;
end;
occbin_setup(likelihood_piecewise_kalman_filter);
