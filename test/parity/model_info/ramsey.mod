// A Ramsey problem (Dynare's tests/optimal_policy/neo_growth_ramsey_common.inc): resid shows the
// original equations, check and model_diagnostics the whole problem's
var k z c U;
varexo e;
parameters beta gamma alpha delta rho s;
beta = 0.987;
gamma = 1;
delta = 0.012;
alpha = 0.4;
rho = 0.95;
s = 0.07;

model;
[name='capital']
k=exp(z)*k(-1)^(alpha)-c+(1-delta)*k(-1);
z=rho*z(-1)+s*e;
U=ln(c);
end;

steady_state_model;
z = 0;
U=ln(c);
end;

shocks;
var e;
stderr 1;
end;

planner_objective ln(c);
ramsey_model(instruments=(k,c), planner_discount=beta);

initval;
   k = ((1/beta-(1-delta))/alpha)^(1/(alpha-1));
   c = k^alpha-delta*k;
end;
steady;
