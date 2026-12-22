// A two-variable model whose second derivatives are zero at the steady state (y = 0) but not
// structurally (6*y(-1)): MATLAB's M_.hessian_eq_zero is false and k_order_pert computes the
// third-order terms (ghxxx). Written for this folder, 2026-12-21 (PYDYNARE_TRIAGE.md #960).
var y c;
varexo e;

parameters rho a b;

rho = 0.5;
a = 1;
b = 0.2;

model;
y = rho*y(-1) + a*y(-1)^3 + e;
c = 0.3*y + b*c(+1);
end;

steady_state_model;
y = 0;
c = 0;
end;

shocks;
var e; stderr 0.1;
end;
