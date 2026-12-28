// A nonlinear model (exp) with a quadratic objective, zero steady state. -DORDER=1 adds order=1 to the command.
@#ifndef ORDER
@#define ORDER=0
@#endif
var x pi r;
varexo u;
model;
pi = 0.99*pi(+1) + 0.1*(exp(x)-1) + u;
x = 0.5*x(+1) + 0.4*x(-1) - (r - pi(+1));
end;
shocks;
var u; stderr 0.01;
end;
planner_objective pi^2 + 0.5*x^2 + 0.1*r^2;
@#if ORDER
discretionary_policy(instruments=(r), irf=0, planner_discount=0.99, order=1);
@#else
discretionary_policy(instruments=(r), irf=0, planner_discount=0.99);
@#endif
evaluate_planner_objective;

verbatim;
fprintf('CHECK conditional welfare %.10f, unconditional %.10f\n', oo_.planner_objective_value.conditional, oo_.planner_objective_value.unconditional);
end;
