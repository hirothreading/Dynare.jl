/* Neoclassical growth with irreversible investment as a constraint of the planner, written for this folder (from Dynare's
 * tests/optimal_policy/neo_growth_ramsey_foresight.mod), with a steady_state_model block given the instruments.
 *   C        1: inv > phi*(delta*kss), a parameter expression (kss is set by the block); 2: inv > 0.2; 3: c < 1.75; 0: none
 *   HIST=1   histval for capital (above its steady state); E the shock of period 1
 *   S        the solver: 0 lmmcp, 2 the default
 *   WELFARE=1 evaluate_planner_objective
 *   UTILITY=1    the objective is the utility; by default the loss (see nk.mod)
 */
@#ifndef C
@#define C=1
@#endif
@#ifndef HIST
@#define HIST=0
@#endif
@#ifndef E
@#define E=-6
@#endif
@#ifndef S
@#define S=0
@#endif
@#ifndef PERIODS
@#define PERIODS=100
@#endif
@#ifndef WELFARE
@#define WELFARE=0
@#endif
@#ifndef UTILITY
@#define UTILITY=0
@#endif
var k z c inv U;
varexo e;
parameters beta gamma alpha delta rho s phi kss;
beta = 0.987;
gamma = 1;
delta = 0.012;
alpha = 0.4;
rho = 0.9;
s = 0.07;
phi = 0.8;
model;
k=inv+(1-delta)*k(-1);
c+inv=exp(z)*k(-1)^(alpha);
z=rho*z(-1)+s*e;
U=ln(c);
end;
steady_state_model;
z = 0;
kss = ((1/beta-(1-delta))/alpha)^(1/(alpha-1));
inv = delta*k;
U=ln(c);
end;
@#if UTILITY
planner_objective ln(c);
@#else
planner_objective -ln(c);
@#endif
ramsey_model(instruments=(k,c), planner_discount=beta);
@#if C > 0
ramsey_constraints;
@#if C == 1
inv > phi*(delta*kss);
@#elseif C == 2
inv > 0.2;
@#elseif C == 3
c < 1.75;
@#endif
end;
@#endif
initval;
   k = ((1/beta-(1-delta))/alpha)^(1/(alpha-1));
   c = k^alpha-delta*k;
end;
steady;
@#if HIST
histval;
k(0) = 60;
end;
@#endif
shocks;
var e;
periods 1;
values @{E};
end;
perfect_foresight_setup(periods=@{PERIODS});
@#if S == 0
perfect_foresight_solver(lmmcp);
@#else
perfect_foresight_solver;
@#endif
@#if WELFARE
evaluate_planner_objective;
@#endif
