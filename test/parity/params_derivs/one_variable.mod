// A model with one endogenous variable. Tests of params_derivs (README.md)
var y;
varexo e;
parameters rho mu;
rho = 0.5; mu = 1.2;
model;
  log(y) = (1 - rho)*log(mu) + rho*log(y(-1)) + e;
end;
steady_state_model;
  y = mu;
end;
shocks;
  var e; stderr 0.1;
end;
steady;
