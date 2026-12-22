// A purely backward linear model (structurally zero Hessian).
var y;
varexo e;

parameters rho mu;

rho = 0.5;
mu = 2;

model;
y = (1-rho)*mu + rho*y(-1) + e;
end;

steady_state_model;
y = mu;
end;

shocks;
var e; stderr 0.1;
end;
