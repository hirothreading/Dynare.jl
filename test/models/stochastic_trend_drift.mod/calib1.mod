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

deterministic_trends;
  y (g);
  ypot (g);
end;

varobs y infl;

// The static model has no solution (the static form of the ypot equation is 0 = g): the steady
// state must be given by a steady_state_model block, as MATLAB Dynare 7.2 requires too
// (test/parity/trend_models/README.md).
steady_state_model;
  y = 100;
  ypot = 100;
  ygap = 0;
  infl = 0;
  r = 0;
end;

steady(nocheck);

stoch_simul(order=1, nonstationary);

calib_smoother(datafile='data.csv', first_obs=2);

