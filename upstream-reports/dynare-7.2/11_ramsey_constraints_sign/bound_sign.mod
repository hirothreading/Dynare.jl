// Lower bound on the policy rate under commitment. The objective is a loss by default and the same function with the
// opposite sign, a utility to maximize, with -DUTILITY=1: the two declare the same problem. -DTWO=1 adds an upper bound.
@#ifndef UTILITY
@#define UTILITY=0
@#endif
@#ifndef TWO
@#define TWO=0
@#endif
var pai x r d;
varexo v;
model;
pai = 0.99*pai(+1) + 0.1*x;
x = x(+1) - (r - pai(+1)) + d;
d = 0.8*d(-1) + v;
end;
@#if UTILITY
planner_objective -(pai^2 + 0.5*x^2 + 0.1*r^2);
@#else
planner_objective pai^2 + 0.5*x^2 + 0.1*r^2;
@#endif
ramsey_model(planner_discount=0.99);
ramsey_constraints;
@#if TWO
-0.01 < r < 0.002;
@#else
r > -0.01;
@#endif
end;
steady;
shocks;
var v;
periods 1:4;
values -0.02;
end;
perfect_foresight_setup(periods=40);
perfect_foresight_solver(lmmcp);

verbatim;
fprintf('CHECK status = %d\n', oo_.deterministic_simulation.status);
fprintf('CHECK r, periods 1 to 8:'); fprintf(' %8.4f', oo_.endo_simul(strcmp('r', M_.endo_names), 2:9)); fprintf('\n');
end;
