// The small model with four priors, for the option prior_trunc of estimation (README_trunc.md): the data pull the parameters to
// values in the tails of their priors, so that the bounds of prior_trunc = 0.05 bind at the posterior mode.
@#include "pb_model.inc"

estimated_params;
stderr e, , , , INV_GAMMA_PDF, 0.3, 0.1;
stderr u, , 0.01, 3, GAMMA_PDF, 0.2, 0.05;
corr e, u, , -0.9, 0.9, BETA_PDF, 0, 0.3, -1, 1;
rho, , 0.05, 0.99, BETA_PDF, 0.3, 0.1;
end;
