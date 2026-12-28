// Conditional welfare with deterministic shocks beside the stochastic ones. The shock of period 1 is u = -0.05 in
// CASE 1 and 2, and e = 0.03, u = -0.05 in CASE 3 and 4. The odd and even cases declare the same shocks, once with a
// range of periods and once period by period.
@#ifndef CASE
@#define CASE=1
@#endif
var y x;
varexo e u;
model;
y = 0.5*y(-1) + x + e + u;
end;
initval;
y = 0;
x = 0;
end;
shocks;
var e; stderr 0.05;
var u; stderr 0.08;
@#if CASE == 1
var e; periods 2:3; values 0.9;
var u; periods 1, 5; values -0.05, 0.4;
@#endif
@#if CASE == 2
var e; periods 2, 3; values 0.9, 0.9;
var u; periods 1, 5; values -0.05, 0.4;
@#endif
@#if CASE == 3
var e; periods 1:2; values 0.03;
var u; periods 1; values -0.05;
@#endif
@#if CASE == 4
var e; periods 1, 2; values 0.03, 0.03;
var u; periods 1; values -0.05;
@#endif
end;
planner_objective -(y^2 + x^2);
ramsey_model(planner_discount=0.95);
steady;
stoch_simul(order=2, irf=0, nograph, noprint);
evaluate_planner_objective;

verbatim;
fprintf('CHECK CASE @{CASE}: conditional welfare (multipliers at steady state) = %.10f\n', oo_.planner_objective_value.conditional.steady_initial_multiplier);
end;
