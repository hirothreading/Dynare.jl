/* Dynare's tests/optimal_policy/neo_growth_ramsey.mod (Copyright (C) 2021 Dynare Team, GPL-3 or later; see
 * SOURCE.md) up to steady, then stoch_simul at order 1: two instruments are declared where the model has one free
 * variable, and the start values are the solution.
 *   KSCALE   factor on the start value of k (1: the solution)
 */
@#ifndef KSCALE
@#define KSCALE=1
@#endif
@#ifndef SIMUL
@#define SIMUL=1
@#endif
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
k=exp(z)*k(-1)^(alpha)-c+(1-delta)*k(-1);
z=rho*z(-1)+s*e;
U=ln(c);
end;
steady_state_model;
z = 0;
U=ln(c);
end;
planner_objective ln(c);
ramsey_model(instruments=(k,c), planner_discount=beta);
initval;
   k = @{KSCALE}*((1/beta-(1-delta))/alpha)^(1/(alpha-1));
   c = k^alpha-delta*k;
end;
steady;
shocks;
var e;
stderr 1;
end;
@#if SIMUL
stoch_simul(order=1, irf=0, nograph);
@#endif
