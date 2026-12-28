// The NKM of the OccBin tests without its constraint (../params_derivs/nkm.mod) with the priors and the observed variables of
// ../occbin_nkm/NKM_common.inc
@#include "../params_derivs/nkm.mod"
varobs yg inom pi;
estimated_params;
varphip,,0,inf,NORMAL_PDF,100,25;
phipi,,,,NORMAL_PDF,2,0.25;
phiy,,0,inf,NORMAL_PDF,0.5,0.25;
h,,,,BETA_PDF,0.8,0.1;
rhos,,,,BETA_PDF,0.8,0.1;
rhoi,,,,BETA_PDF,0.8,0.1;
sigz,,,,INV_GAMMA_PDF,0.005,0.005;
sigs,,,,INV_GAMMA_PDF,0.005,0.005;
sigi,,,,INV_GAMMA_PDF,0.002,0.002;
end;
