// The model of test/parity/trend_models/calib1_matlab.mod (a random walk with drift, observed with a linear
// trend), with priors for the likelihood_filters fixtures (README.md).
var y ygap ypot infl r;
varexo eg ep;

parameters g rho phi gamma theta;

rho = 0.8;
phi = 0.1;
gamma = 1.5;
theta = 0.1;
g = 2;

model;
  y = ygap + ypot;
  ypot = ypot(-1) + g + 0.2*ep;
  ygap = rho*ygap(-1) - phi*r + eg;
  infl = infl(+1) + theta*ygap;
  r = gamma*infl;
end;

shocks;
  var eg; stderr 1.0;
  var ep; stderr 1.0;
end;

steady_state_model;
  y = 100;
  ypot = 100;
  ygap = 0;
  infl = 0;
  r = 0;
end;

steady(nocheck);

estimated_params;
rho, beta_pdf, 0.8, 0.1;
phi, gamma_pdf, 0.1, 0.05;
gamma, normal_pdf, 1.5, 0.25;
theta, gamma_pdf, 0.1, 0.05;
stderr eg, inv_gamma_pdf, 1, inf;
stderr ep, inv_gamma_pdf, 1, inf;
end;
