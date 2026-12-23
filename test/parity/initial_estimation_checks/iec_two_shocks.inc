// The model of ../covariance_checks/cc_model.inc without the shock v: two declared shocks for three
// observed variables (README.md, part a).
var y c k;
varexo e u;
parameters rho;
rho = 0.6;
model;
y = rho*y(-1) + e + 0.5*u;
c = 0.4*c(-1) + 0.3*y + u;
k = 0.9*k(-1) + 0.1*y;
end;
steady_state_model;
y = 0;
c = 0;
k = 0;
end;
varobs y c k;
