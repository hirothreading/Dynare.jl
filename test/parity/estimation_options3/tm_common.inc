// The trend model of ../trend_models/calib1_matlab.mod (a random walk with drift and a stationary gap,
// observation_trends y (g)) without its stoch_simul and calib_smoother commands, with an estimated_params
// block so that MATLAB runs estimation (see README.md). The varobs statement is in each .mod.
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

observation_trends;
  y (g);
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
rho, 0.75, beta_pdf, 0.7, 0.1;
phi, 0.12, gamma_pdf, 0.1, 0.05;
stderr eg, 0.9, inv_gamma_pdf, 1, inf;
end;
