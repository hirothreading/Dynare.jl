/* test/models/nk_ramsey/nk_ramsey.mod (VARIANT=0), nk_ramsey_1.mod (1), nk_ramsey_2.mod (2) and nk_ramsey_3.mod (3)
 * in one file: a complete steady_state_model block without instruments, two partial ones, and initval only.
 */
@#ifndef VARIANT
@#define VARIANT=0
@#endif
@#ifndef SIMUL
@#define SIMUL=1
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
@#if VARIANT == 0
steady_state_model;
pai=1;
r=1/beta;
c=((epsilon-1)/(epsilon*phi))^(1/(gamma+1));
n=c;
a=0;
end;
@#endif
@#if VARIANT == 1
steady_state_model;
  r = 1/beta;
  c = n;
  a = 0;
end;
initval;
pai=1;
n = 1.5;
end;
@#endif
@#if VARIANT == 2
initval;
pai=1;
r=1;
c=11;
n=1;
a=0;
end;
@#endif
@#if VARIANT == 3
steady_state_model;
r=1/beta;
c=((epsilon-1)/(epsilon*phi))^(1/(gamma+1));
n=c;
a=0;
end;
initval;
  pai = 2;
end;
@#endif
shocks;
var u; stderr 0.008;
end;
planner_objective(ln(c)-phi*((n^(1+gamma))/(1+gamma)));
ramsey_model(planner_discount=0.99);
@#ifdef NOCHECK
steady(nocheck);
@#else
steady;
@#endif
@#if SIMUL
stoch_simul(order=1, irf=0, nograph);
@#endif
