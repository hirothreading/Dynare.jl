// Estimated: two shock standard deviations, the standard deviation of the measurement error on dy and two
// autocorrelations (priors of ../priors_shocks/ps_me.mod).
estimated_params;
stderr ea,0.4618,0.01,3,INV_GAMMA_PDF,0.1,2;
stderr eb,0.1818513,0.025,5,INV_GAMMA_PDF,0.1,2;
stderr dy,0.2,0.001,1,INV_GAMMA_PDF,0.2,2;
crhoa,.9676 ,.01,.9999,BETA_PDF,0.5,0.20;
crhob,.2703,.01,.9999,BETA_PDF,0.5,0.20;
end;
