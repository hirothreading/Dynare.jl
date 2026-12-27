/* Written for this folder: a nonlinear model at a nonzero steady state (steady_state_model block) that also has a parameter
 * computed by the block, an auxiliary variable and a variable that the block leaves out.
 *   BLOCK=0        no block: the residuals at zero are not zero (info 65); 2: a block with a wrong value; 3: 2 and nocheck
 *   PART=1         the block leaves out a variable whose steady state is zero; 2: whose steady state isn't, given by initval;
 *                  3: the same without initval
 *   ORDER          order=... of the command (none without it); AFTER=1: evaluate_planner_objective after the command,
 *                  2: stoch_simul at order 2
 */
@#ifndef BLOCK
@#define BLOCK=1
@#endif
@#ifndef PART
@#define PART=0
@#endif
@#ifndef ORDER
@#define ORDER=0
@#endif
@#ifndef AFTER
@#define AFTER=0
@#endif
var Y P R A yh ph;
varexo ea eu;
parameters beta kappa rho Rss psi;
beta = 0.985; kappa = 0.15; rho = 0.8;
model;
[name='Euler equation']
1 = beta*R/P(+1)*(Y/Y(+1))^2*exp(ea);
[name='Phillips curve']
log(P) = beta*log(P(+1)) + kappa*log(Y/2) + psi*log(A)*log(A(-2)) + eu;
[name='technology']
log(A) = rho*log(A(-1)) + ea;
yh = log(Y) - log(2) - 0.2*log(A);
ph = log(P);
end;
@#if BLOCK
steady_state_model;
Rss = 1/beta;
psi = Rss/10;
A = 1;
@#if BLOCK >= 2
Y = 2.1;
@#else
Y = 2;
@#endif
P = 1;
@#if PART < 2
R = Rss;
@#endif
@#if PART != 1
yh = 0;
@#endif
ph = 0;
end;
@#endif
@#if PART == 2
initval;
R = 1/0.985;
end;
@#endif
@#if BLOCK == 3
steady(nocheck);
@#endif
shocks;
var ea; stderr 0.02;
var eu; stderr 0.01;
end;
planner_objective ph^2 + 0.3*yh^2;
discretionary_policy(instruments=(R), planner_discount=beta, irf=10, discretionary_tol=1e-12
@#if ORDER
    , order=@{ORDER}
@#endif
    , nograph);
@#if AFTER == 1
evaluate_planner_objective;
@#endif
@#if AFTER == 2
stoch_simul(irf=10, nograph);
@#endif
