/* Dynare's tests/optimal_policy/neo_growth_ramsey_foresight.mod (Copyright (C) 2021 Dynare Team, GPL-3 or later; see
 * SOURCE.md): a perfect-foresight version of the neo-classical growth model. The end of the original, which
 * compares with the results file of another model, is replaced by the command.
 *   HIST=1   histval for the capital stock
 */
@#ifndef HIST
@#define HIST=0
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
   k = ((1/beta-(1-delta))/alpha)^(1/(alpha-1));
   c = k^alpha-delta*k;
end;
steady;
@#if HIST
histval;
k(0) = 20;
end;
@#endif
shocks;
var e;
periods 1;
values 1;
end;
perfect_foresight_setup(periods=200);
perfect_foresight_solver;
evaluate_planner_objective;
