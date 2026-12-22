// smoother2histval after the classical smoother at the mode (no MCMC): the contrast to s2h_mcmc.mod. See README.md.
@#include "s2h_common.inc"
estimated_params;
rho1, 0.5, 0.01, 0.99, beta_pdf, 0.5, 0.15;
rho2, 0.2, -0.5, 0.5, normal_pdf, 0.2, 0.05;
stderr e, inv_gamma_pdf, 0.1, 2;
stderr u, inv_gamma_pdf, 0.05, 2;
end;

varobs w z;

estimation(datafile='s2h_data.csv', mode_compute=4, mh_replic=0, smoother, consider_all_endogenous, plot_priors=0, nograph, nodiagnostic);
smoother2histval;
