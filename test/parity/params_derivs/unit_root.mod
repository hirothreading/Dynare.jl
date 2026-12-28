// A random walk x, a stationary z with mean mu, y = x + z (nonstationary), its first difference dy and a forward-looking stationary
// variable w: the static Jacobian is singular. Tests of params_derivs (README.md)
var x z y dy w;
varexo ex ez;
parameters rho_z mu beta gamma;
rho_z = 0.8; mu = 0.4; beta = 0.9; gamma = 1.7;
model;
  x = x(-1) + ex;
  z = (1 - rho_z)*mu + rho_z*z(-1) + ez;
  y = x + z;
  dy = y - y(-1);
  w = beta*w(+1) + z^gamma;
end;
steady_state_model;
  x = 0; z = mu; y = mu; dy = 0; w = mu^gamma/(1 - beta);
end;
shocks;
  var ex; stderr 0.01;
  var ez; stderr 0.005;
end;
steady;
