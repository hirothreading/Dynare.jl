/* Two complementarity conditions that exchange the equations of a model without a planner (the condition on b is on the first
 * equation, the one on a on the second), written for this folder: the order of the equations for the solver.
 *   S=2 the default solver, which ignores the bounds
 */
@#ifndef S
@#define S=0
@#endif
var a b c;
varexo e u;
model;
b = 0.5*b(-1) + 0.2*b(+1) + 0.1*a + e _|_ b > -0.05;
c = 0.3*c(-1) + a - b _|_ c < 0.15;
a = 0.4*a(-1) + 0.1*a(+1) - 0.1*b^2 + u _|_ -1 < a < 0.08;
end;
initval;
a = 0; b = 0; c = 0;
end;
steady;
shocks;
var e;
periods 1:3;
values -0.1;
var u;
periods 2, 5;
values 0.1, 0.2;
end;
perfect_foresight_setup(periods=20);
@#if S == 2
perfect_foresight_solver;
@#else
perfect_foresight_solver(lmmcp);
@#endif
