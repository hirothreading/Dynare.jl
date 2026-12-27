/* Dynare's tests/optimal_policy/nk_ramsey_det.mod (see SOURCE.md) without write_latex_static_model and rplot, with
 * evaluate_planner_objective: perfect foresight.
 *   NOISE    1: the shock in periods 1 to 3 and 10; HIST=1: histval for a (the others are 0)
 *   ENDVAL=1 a permanent change of the shock (initial and terminal steady states differ)
 */
@#ifndef NOISE
@#define NOISE=0
@#endif
@#ifndef HIST
@#define HIST=0
@#endif
@#ifndef ENDVAL
@#define ENDVAL=0
@#endif
var pai, c, n, r, a;
varexo u;
parameters beta, rho, epsilon, omega, phi, gamma;
beta=0.99;
gamma=3;
omega=17;
epsilon=8;
phi=1;
rho=0.95;
model;
a=rho*(a(-1))+u;
1/c=beta*(1/(c(+1)))*(r/(pai(+1)));
omega*pai*(pai-1)=beta*omega*(c/(c(+1)))*(pai(+1))*(pai(+1)-1)+epsilon*exp(a)*n*(c/exp(a)*phi*n^gamma-(epsilon-1)/epsilon);
(exp(a))*n=c+(omega/2)*((pai-1)^2);
end;
initval;
pai=1;
r=1/beta;
c=0.9671684882;
n=0.9671684882;
a=0;
end;
planner_objective(ln(c)-phi*((n^(1+gamma))/(1+gamma)));
ramsey_model(planner_discount=0.99);
steady;
@#if ENDVAL
endval;
pai=1;
r=1/beta;
c=0.9671684882;
n=0.9671684882;
a=0.02;
u=0.001;
end;
steady;
@#else
@#if HIST
histval;
a(0)=-0.01;
end;
@#endif
shocks;
var u;
@#if NOISE
periods 1:3, 10;
values 0.008, -0.01;
@#else
periods 1;
values 0.008;
@#endif
end;
@#endif
perfect_foresight_setup(periods=200);
perfect_foresight_solver(maxit=20);
evaluate_planner_objective;
