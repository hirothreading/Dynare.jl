// Small linear model with three shocks and three observed variables, for the calibrated cases of
// make_fixtures.m (README.md, part a). Each case file (cc_<case>.inc) adds its shocks blocks and its
// estimated_params block; make_fixtures.m adds one command (stoch_simul, estimation, calib_smoother or
// perfect foresight).
var y c k;
varexo e u v;
parameters rho;
rho = 0.6;
model;
y = rho*y(-1) + e + 0.5*u;
c = 0.4*c(-1) + 0.3*y + u + v;
k = 0.9*k(-1) + 0.1*y + v;
end;
steady_state_model;
y = 0;
c = 0;
k = 0;
end;
varobs y c k;
