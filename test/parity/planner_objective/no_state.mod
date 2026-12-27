/* Written for this folder: planner's problems without any state variable (no lag, and no lead in the constraints, so no
 * lagged multiplier).
 *   LQ=1     linear constraint, quadratic objective (zero Hessian of the model); 0: nonlinear constraint
 *   ORDER    order of stoch_simul (default 2); DET=1: a shock in period 1
 */
@#ifndef LQ
@#define LQ=0
@#endif
@#ifndef ORDER
@#define ORDER=2
@#endif
@#ifndef DET
@#define DET=0
@#endif
var y x;
varexo e;
parameters a;
a = 0.5;
model;
@#if LQ
y = 1 + a*x + e;
@#else
y = exp(a*x + e);
@#endif
end;
initval;
y = 1;
x = 0.1;
end;
shocks;
var e; stderr 0.2;
@#if DET
var e; periods 1; values 0.1;
@#endif
end;
planner_objective -(y-1.3)^2 - 0.5*x^2;
ramsey_model(planner_discount=0.9);
steady;
stoch_simul(order=@{ORDER}, irf=0, nograph);
evaluate_planner_objective;
