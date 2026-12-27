/* A Ramsey problem without a steady state, written for this folder: the planner's first-order condition has no root
 * (the objective increases without bound in the instrument x). BLOCK=1: steady_state_model conditional on x
 * (csolve); 0: numerical solution for both variables.
 */
@#ifndef BLOCK
@#define BLOCK=0
@#endif
var x y;
varexo e;
parameters rho;
rho = 0.5;
model;
y = rho*y(-1) + (1-rho)*x + e;
end;
@#if BLOCK
steady_state_model;
y = x;
end;
@#endif
initval;
x = 1;
y = 1;
end;
planner_objective exp(y/10)+x;
ramsey_model(planner_discount=0.9, instruments=(x));
steady;
