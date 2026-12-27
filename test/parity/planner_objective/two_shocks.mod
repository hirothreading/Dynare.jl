/* A planner's problem written for this folder, to see what the other models can't: two shocks, three predetermined
 * variables, an objective with cross derivatives (c with g, declared in the other order than in the objective; b with
 * n) and a function (normcdf), all second derivatives of the policy functions nonzero.
 *   ORDER    order of stoch_simul (default 2); CORR=1: correlated shocks
 *   HIST=1   histval for the three states; 2: a block that sets only one of them (the others are 0)
 *   DET      deterministic shocks beside the variances: 1: both in period 1; 2: periods 0, 1 and 3;
 *            3: only after period 1; 4: a shock over the periods 2:3 before one in period 1, which is followed by
 *            another (MATLAB takes the wrong one); 5: the values of 4, period by period (MATLAB takes the right one);
 *            6: a shock over the periods 1:2 (MATLAB stops); 7: the values of 6, period by period; 8: mshocks
 *   XSS=1    a nonzero steady state of the shock e
 *   BETA     planner's discount factor (default 0.95)
 */
@#ifndef ORDER
@#define ORDER=2
@#endif
@#ifndef CORR
@#define CORR=0
@#endif
@#ifndef HIST
@#define HIST=0
@#endif
@#ifndef DET
@#define DET=0
@#endif
@#ifndef XSS
@#define XSS=0
@#endif
@#ifndef BETA
@#define BETA=0.95
@#endif
var y z b g c n k;   // y, z, b, g first: MATLAB's Ramsey steady state needs it (PORTING_STATUS.md)
varexo e u;
parameters alpha delta rho rhob psi chi eta omega;
alpha = 0.3;
delta = 0.1;
rho = 0.8;
rhob = 0.5;
psi = 0.4;
chi = 0.3;
eta = 1.5;
omega = 0.1;
model;
y = exp(z)*k(-1)^alpha*n^(1-alpha);
c + g + k = y + (1-delta)*k(-1);
z = rho*z(-1) + e + 0.3*u;
b = rhob*b(-1) + u;
end;
initval;
@#if XSS
c = 0.766546;
g = 0.453317;
n = 1.058173;
k = 2.984089;
y = 1.518271;
b = 0;
e = 0.01;
z = 0.05;
@#else
c = 0.714;
g = 0.422;
n = 1.058;
k = 2.778;
y = 1.414;
b = 0;
z = 0;
@#endif
end;
@#if HIST == 1
histval;
k(0) = 2.5;
z(0) = 0.02;
b(0) = -0.03;
end;
@#endif
@#if HIST == 2
histval;
k(0) = 2.7;
end;
@#endif
shocks;
var e; stderr 0.05;
var u; stderr 0.08;
@#if CORR
corr e, u = 0.4;
@#endif
@#if DET == 1
var e; periods 1; values 0.03;
var u; periods 1; values -0.05;
@#endif
@#if DET == 2
var e; periods 0, 1, 3; values 0.9, 0.03, 0.7;
@#endif
@#if DET == 3
var e; periods 2, 4; values 0.9, 0.03;
@#endif
@#if DET == 4
var e; periods 2:3; values 0.9;
var u; periods 1, 5; values -0.05, 0.4;
@#endif
@#if DET == 5
var e; periods 2, 3; values 0.9, 0.9;
var u; periods 1, 5; values -0.05, 0.4;
@#endif
@#if DET == 6
var e; periods 1:2; values 0.03;
var u; periods 1; values -0.05;
@#endif
@#if DET == 7
var e; periods 1, 2; values 0.03, 0.03;
var u; periods 1; values -0.05;
@#endif
end;
@#if DET == 8
mshocks;
var e; periods 1; values 1.5;
end;
@#endif
planner_objective omega*normcdf(c) + ln(c+psi*g) + chi*ln(g) - exp(b)*n^(1+eta)/(1+eta);
ramsey_model(planner_discount=@{BETA});
steady;
stoch_simul(order=@{ORDER}, irf=0, nograph) c g;
evaluate_planner_objective;
