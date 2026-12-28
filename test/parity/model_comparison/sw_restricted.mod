// sw_full.mod with the response of the interest rate to inflation fixed at its prior mean, and the comparison of the two.
@#include "sw2007_model.inc"
crpi = 1.5;
estimated_params;
stderr ea,0.4618,0.01,3,INV_GAMMA_PDF,0.1,2;
stderr em,0.2397,0.01,3,INV_GAMMA_PDF,0.1,2;
cprobp,0.7813,0.5,0.95,BETA_PDF,0.5,0.10;
end;
varobs dy dc dinve labobs pinfobs dw robs;
estimation(datafile='usmodel_data.csv', first_obs=1, nobs=80, mode_file=sw_restricted_mode, mode_compute=0, mh_replic=0, plot_priors=0, nograph, nodiagnostic);
model_comparison sw_full(0.4) sw_restricted(0.6);
