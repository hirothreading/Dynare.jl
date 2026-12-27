/* test/models/cgg/cgg_ramsey.mod with commands: a linear-quadratic problem (steady state zero), the case of a zero
 * Hessian of the model.
 *   ORDER    order of stoch_simul; without it, a bare stoch_simul (order 2)
 *   BETA     planner's discount factor (default 0.98; 1 is the default of the command and gives infinite welfare)
 *   LINEAR   1 (default): model(linear); 0: model
 *   HIST=1   histval; DET=1: shocks in period 1; HP=1: hp_filter
 *   SHIFT=1  constant and linear terms in the objective; QUARTIC=1: not quadratic (the option linear forces order 1 in
 *            stoch_simul but the model's Hessian isn't zero)
 *   RW=1     a random walk beside the model (a nonstationary state variable); 2: and in the objective
 */
@#ifndef BETA
@#define BETA=0.98
@#endif
@#ifndef LINEAR
@#define LINEAR=1
@#endif
@#ifndef HIST
@#define HIST=0
@#endif
@#ifndef DET
@#define DET=0
@#endif
@#ifndef HP
@#define HP=0
@#endif
@#ifndef RW
@#define RW=0
@#endif
@#ifndef QUARTIC
@#define QUARTIC=0
@#endif
@#ifndef SHIFT
@#define SHIFT=0
@#endif
var y pie r
@#if RW
    w
@#endif
;
varexo e_y e_pie;
parameters delta sigma alpha kappa;
delta =  0.44;
kappa =  0.18;
alpha =  0.48;
sigma = -0.06;
@#if LINEAR
model(linear);
@#else
model;
@#endif
y  = delta * y(-1)  + (1-delta)*y(+1)+sigma *(r - pie(+1)) + e_y;
pie  =   alpha * pie(-1) + (1-alpha) * pie(+1) + kappa*y + e_pie;
@#if RW
w = w(-1) + e_y;
@#endif
end;
@#if HIST
histval;
y(0) = 0.3;
pie(0) = -0.2;
end;
@#endif
shocks;
var e_y;
stderr 0.63;
var e_pie;
stderr 0.4;
@#if DET
var e_y; periods 1; values 0.5;
var e_pie; periods 1; values -0.4;
@#endif
end;
@#if RW == 2
planner_objective pie^2 + y^2 + 0.01*w^2;
@#else
@#if QUARTIC
planner_objective pie^2 + y^2 + y^4;
@#else
@#if SHIFT
planner_objective (pie-0.1)^2 + y^2 + 0.3*y*pie + 2;
@#else
planner_objective pie^2 + y^2 + 0.3*y*pie;
@#endif
@#endif
@#endif
ramsey_model(planner_discount=@{BETA});
steady;
@#ifdef ORDER
@#if HP
stoch_simul(order=@{ORDER}, irf=0, nograph, hp_filter=1600);
@#else
stoch_simul(order=@{ORDER}, irf=0, nograph);
@#endif
@#else
stoch_simul(irf=0, nograph);
@#endif
evaluate_planner_objective;
