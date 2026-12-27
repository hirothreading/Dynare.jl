/* A nonlinear New Keynesian model under commitment with a lower bound on the policy rate, written for this folder (the
 * technology and prices of Dynare's tests/optimal_policy/nk_ramsey_det.mod with a preference shock).
 *   C        the bounds: 0 none; 1 the zero lower bound r > 1; 2 a parameter expression above the steady state for part of
 *            the path: r > 1 + share*(1/beta-1); 3 r > 1 and n < nmax; 4 two-sided on r; 5 a bound on c alone; 6 one that
 *            never binds; 7 the bound in the terminal steady state only (ENDVAL=1)
 *   SHOCK    the preference shock: 0 none; 1 periods 1 to 4; 2 a larger one, periods 3 to 8
 *   ENDVAL=1 a permanent change of the discount rate (the terminal steady state differs); HIST=1 histval
 *   S        the solver: 0 lmmcp, 1 stack_solve_algo=7 and solve_algo=10, 2 the default (Newton, no bounds),
 *            3 the default, then lmmcp from its solution, 4 lmmcp twice (the second starts from what the first left)
 *   ERRORS=1 perfect foresight with expectation errors: the preference shock is a surprise in period 3
 *   PERIODS  WELFARE=1 evaluate_planner_objective
 *   UTILITY=1    the objective is the utility; by default the loss (minus the utility): the first-order conditions are the same, but
 *            the sign of the complementarity condition is right for a loss only (README.md)
 */
@#ifndef C
@#define C=1
@#endif
@#ifndef SHOCK
@#define SHOCK=1
@#endif
@#ifndef ENDVAL
@#define ENDVAL=0
@#endif
@#ifndef HIST
@#define HIST=0
@#endif
@#ifndef S
@#define S=0
@#endif
@#ifndef ERRORS
@#define ERRORS=0
@#endif
@#ifndef PERIODS
@#define PERIODS=40
@#endif
@#ifndef WELFARE
@#define WELFARE=0
@#endif
@#ifndef UTILITY
@#define UTILITY=0
@#endif
var pai, c, n, r, a, d;
varexo u, v;
parameters beta, rho, epsilon, omega, phi, gamma, share, nmax;
beta=0.99;
gamma=3;
omega=17;
epsilon=8;
phi=1;
rho=0.8;
share=0.5;
nmax=0.968;
model;
a=rho*a(-1)+u;
d=v;
1/c=beta*exp(d)*(1/(c(+1)))*(r/(pai(+1)));
omega*pai*(pai-1)=beta*exp(d)*omega*(c/(c(+1)))*(pai(+1))*(pai(+1)-1)+epsilon*exp(a)*n*(c/exp(a)*phi*n^gamma-(epsilon-1)/epsilon);
(exp(a))*n=c+(omega/2)*((pai-1)^2);
end;
initval;
pai=1;
r=1/beta;
c=0.9671684882;
n=0.9671684882;
a=0;
d=0;
end;
@#if UTILITY
planner_objective(ln(c)-phi*((n^(1+gamma))/(1+gamma)));
@#else
planner_objective(-(ln(c)-phi*((n^(1+gamma))/(1+gamma))));
@#endif
ramsey_model(planner_discount=0.99);
@#if C > 0
ramsey_constraints;
@#if C == 1
r > 1;
@#elseif C == 2
r > 1+share*(1/beta-1);
@#elseif C == 3
r > 1;
n < nmax;
@#elseif C == 4
1 < r < 1/beta+0.002;
@#elseif C == 5
c > 0.95;
@#elseif C == 6
r > 0.5;
n < 2;
@#elseif C == 7
r > 1.005;
@#endif
end;
@#endif
steady;
@#if ENDVAL
endval;
pai=1;
r=1/beta;
c=0.9671684882;
n=0.9671684882;
a=0;
v=0.008;
end;
steady;
@#endif
@#if HIST
histval;
a(0)=-0.03;
end;
@#endif
@#if ERRORS
shocks(learnt_in=3);
var v;
periods 3:6;
values 0.015;
end;
perfect_foresight_with_expectation_errors_setup(periods=@{PERIODS});
perfect_foresight_with_expectation_errors_solver(lmmcp);
@#else
@#if SHOCK
shocks;
var v;
@#if SHOCK == 1
periods 1:4;
values 0.015;
@#else
periods 3:8, 12;
values 0.03, -0.01;
@#endif
end;
@#endif
perfect_foresight_setup(periods=@{PERIODS});
@#if S == 0
perfect_foresight_solver(lmmcp);
@#elseif S == 1
perfect_foresight_solver(stack_solve_algo=7, solve_algo=10);
@#elseif S == 3
perfect_foresight_solver;
perfect_foresight_solver(lmmcp);
@#elseif S == 4
perfect_foresight_solver(lmmcp);
perfect_foresight_solver(lmmcp);
@#else
perfect_foresight_solver;
@#endif
@#endif
@#if WELFARE
evaluate_planner_objective;
@#endif
