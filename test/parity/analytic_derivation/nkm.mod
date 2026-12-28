// The NKM of ../occbin_nkm without its OccBin constraint (../params_derivs/nkm.mod) with the observed variables, the estimated parameters and the
// data of ../occbin_nkm/NKM_common.inc. Its steady_state_model block sets two parameters. ME: with estimated measurement errors on two of the
// observed variables; COMMAND: the options of an estimation command
@#include "../params_derivs/nkm.mod"
varobs yg inom pi;
@#ifdef ME
shocks;
var yg; stderr 0.002;
var pi; stderr 0.001;
var inom; stderr 0.0005;
end;
@#endif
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
@#ifdef ME
stderr yg, 0.002, inv_gamma_pdf, 0.002, 0.001;
stderr pi, 0.001, gamma_pdf, 0.001, 0.0005;
@#endif
end;
@#ifdef COMMAND
estimation(order=1, datafile='nkm_data.csv', nobs=120, mh_replic=0, plot_priors=0, nograph, @{COMMAND});
@#endif
