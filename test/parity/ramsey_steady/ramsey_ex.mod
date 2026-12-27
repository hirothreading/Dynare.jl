/* The Ramsey example of Juillard, Michel (2011): User manual for optimal policy package, MONFISPOL FP7
 * project SSH-225149, Deliverable 1.1.2, as in Dynare's test suite (tests/optimal_policy/Ramsey/ramsey_ex.mod,
 * ramsey_ex_initval.mod, ramsey_ex_initval_AR2.mod, ramsey_ex_aux.mod, ramsey_histval.mod; see SOURCE.md), in one
 * file with macro switches; the commands after stoch_simul are cut.
 *   BLOCK=1   steady_state_model conditional on the instrument r (otherwise: numerical, from initval)
 *   AR2=1     technology in logs with a second lag: a multiplier gets an auxiliary variable (lead)
 *   EXOLAG=1  u(-1) in the technology process (exogenous auxiliary variable)
 *   AUX=1     the extra variables with leads and lags of ramsey_ex_aux.mod (an EXPECTATION auxiliary variable
 *             comes before the multipliers)
 *   START     0: near the solution; 1: farther away; 2: no initval for c (non-finite residuals)
 *   SIMUL     number of stoch_simul commands (default 1)
 *   ALGO, TOLF, TOLX, MAXIT, NOCHECK: options of steady; STEADY=0: no steady command
 * The original block calls the function find_c.m (csolve): replaced here by Newton steps written out, so
 * that the block is the same in MATLAB and Julia.
 */
@#ifndef BLOCK
@#define BLOCK=0
@#endif
@#ifndef AR2
@#define AR2=0
@#endif
@#ifndef EXOLAG
@#define EXOLAG=0
@#endif
@#ifndef AUX
@#define AUX=0
@#endif
@#ifndef START
@#define START=0
@#endif
@#ifndef STEADY
@#define STEADY=1
@#endif
@#ifndef SIMUL
@#define SIMUL=1
@#endif
@#ifndef R0
@#define R0=1
@#endif
var pai, c, n, r, a
@#if AUX
    junk_endo_backward, junk_endo_forward, junk_expectation, junk_exo_backward, junk_exo_forward
@#endif
;
varexo u;
parameters beta, rho, epsilon, omega, phi, gamma;
beta=0.99;
gamma=3;
omega=17;
epsilon=8;
phi=1;
rho=0.95;
model;
@#if AR2
log(a) = rho*log(a(-2))+u;
@#else
@#if EXOLAG
a = rho*a(-1)+u+u(-1);
@#else
a = rho*a(-1)+u;
@#endif
@#endif
1/c = beta*r/(c(+1)*pai(+1));
@#if AR2
pai*(pai-1)/c = beta*pai(+1)*(pai(+1)-1)/c(+1)+epsilon*phi*n^(gamma+1)/omega -a*n*(epsilon-1)/(omega*c);
@#else
pai*(pai-1)/c = beta*pai(+1)*(pai(+1)-1)/c(+1)+epsilon*phi*n^(gamma+1)/omega -exp(a)*n*(epsilon-1)/(omega*c);
@#endif
@#if AUX
junk_endo_backward=c(+2);
junk_endo_forward=c(-2);
junk_expectation=EXPECTATION(-1)(c(+1));
junk_exo_backward=u(-2);
junk_exo_forward=u(+2);
@#endif
@#if AR2
a*n = c+(omega/2)*(pai-1)^2;
@#else
exp(a)*n = c+(omega/2)*(pai-1)^2;
@#endif
end;
initval;
@#if BLOCK
r = @{R0};
@#else
r = 1;
a = @{AR2};
@#if START == 0
pai = beta;
c = 0.9665;
n = 0.9673;
@#if AUX
junk_endo_backward=0.9665;
junk_endo_forward=0.9665;
junk_expectation=0.9665;
@#endif
@#endif
@#if START == 1
pai = 1.1;
c = 0.7;
n = 0.8;
@#endif
@#endif
end;
@#if BLOCK
steady_state_model;
a = @{AR2};
pai = beta*r;
q = (omega/2)*(pai-1)^2;
c_0 = 0.96;
@#for i in 1:12
f_@{i} = (1-beta)*pai*(pai-1) - epsilon*phi*c_@{i-1}*(c_@{i-1}+q)^(gamma+1)/omega + (c_@{i-1}+q)*(epsilon-1)/omega;
g_@{i} = -epsilon*phi*((c_@{i-1}+q)^(gamma+1)+(gamma+1)*c_@{i-1}*(c_@{i-1}+q)^gamma)/omega + (epsilon-1)/omega;
c_@{i} = c_@{i-1} - f_@{i}/g_@{i};
@#endfor
c = c_12;
n = c+q;
@#if AUX
junk_endo_backward=c;
junk_endo_forward=c;
junk_expectation=c;
junk_exo_backward=0;
junk_exo_forward=0;
@#endif
end;
@#endif
shocks;
var u; stderr 0.008;
end;
planner_objective(ln(c)-phi*((n^(1+gamma))/(1+gamma)));
ramsey_model(planner_discount=0.99,instruments=(r));
@#if STEADY
@#ifdef ALGO
steady(solve_algo=@{ALGO});
@#else
@#ifdef TOLF
steady(tolf=@{TOLF});
@#else
@#ifdef TOLX
steady(tolx=@{TOLX});
@#else
@#ifdef MAXIT
steady(maxit=@{MAXIT});
@#else
@#ifdef NOCHECK
steady(nocheck);
@#else
steady;
@#endif
@#endif
@#endif
@#endif
@#endif
@#endif
@#if SIMUL
@#for i in 1:SIMUL
stoch_simul(order=1, irf=0, nograph);
@#endfor
@#endif
