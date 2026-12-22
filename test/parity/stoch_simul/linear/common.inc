// A linear model written with `model;` (not `model(linear)`): its second derivatives are
// structurally zero, so MATLAB's M_.hessian_eq_zero is true and stoch_simul goes back to order 1
// at orders 2 and 3. Non-zero steady state. Written for this folder, 2026-12-21 (PYDYNARE_TRIAGE.md #960).
var y c;
varexo e u;

parameters rho mu b;

rho = 0.5;
mu = 2;
b = 0.2;

model;
y = (1-rho)*mu + rho*y(-1) + e;
c = 0.3*y + b*c(+1) + u;
end;

steady_state_model;
y = mu;
c = 0.3*mu/(1-b);
end;

shocks;
var e; stderr 0.1;
var u; stderr 0.05;
end;
