/* Dynare's tests/discretionary_policy/dennis_1.mod (see SOURCE.md) with macro switches.
 *   IRF, PERIODS   options of the command (defaults 10 and 0)
 *   PD             planner_discount: 1 (default) the parameter beta, 2 the number 0.97, 0 not given
 *   TOL, MAXIT     1: discretionary_tol=1e-12, 2: 1e-3; maxit
 *   LAG=1          the instrument also appears with a lag (an auxiliary state of Dennis's algorithm)
 *   LONG=1         lags and leads of two periods and a lagged shock (auxiliary variables of the preprocessor)
 *   CALLS          2: a second command with the instrument and irf only, 3: with other parameter values, 4: with its own
 *                  planner_discount, 5: without any option, 6: as 2 without irf
 *   HIST=1         histval; DET=1: a deterministic shock in period 1; EXOSS=1: nonzero steady state of a shock
 *   CORR=1         correlated shocks; RW=1: a unit root in a state that the objective doesn't weigh
 *   AFTER          1: evaluate_planner_objective, 2: stoch_simul with other options, 3: the variance of a shock changed, then
 *                  evaluate_planner_objective, 4: a stoch_simul without order (2)
 *   OPTS           options of stoch_simul: 1 (conditional_variance_decomposition, ar, contemporaneous_correlation), 2 hp_filter,
 *                  3 relative_irf and irf_shocks, 4 noprint, 5 order=2, 6 loglinear, 7 qz_criterium=1.2
 *   BAD            failures: 1 a constant in the model, 2 a linear term in the objective, 3 no equation left out, 4 two
 *                  instruments declared, 5 the instrument is a shock, 6 an explosive state, 7 weight with an infinite second derivative,
 *                  8 two equations left out, one instrument, 9 weight NaN, 10 no instruments
 *   RESID=1        resid before the command (as in the original), STEADY=1: steady (2: from another start than zero), CHECK=1: check
 */
@#ifndef IRF
@#define IRF=10
@#endif
@#ifndef PERIODS
@#define PERIODS=0
@#endif
@#ifndef PD
@#define PD=1
@#endif
@#ifndef TOL
@#define TOL=0
@#endif
@#ifndef MAXIT
@#define MAXIT=0
@#endif
@#ifndef LAG
@#define LAG=0
@#endif
@#ifndef LONG
@#define LONG=0
@#endif
@#ifndef CALLS
@#define CALLS=1
@#endif
@#ifndef HIST
@#define HIST=0
@#endif
@#ifndef DET
@#define DET=0
@#endif
@#ifndef EXOSS
@#define EXOSS=0
@#endif
@#ifndef CORR
@#define CORR=0
@#endif
@#ifndef RW
@#define RW=0
@#endif
@#ifndef AFTER
@#define AFTER=0
@#endif
@#ifndef OPTS
@#define OPTS=0
@#endif
@#ifndef BAD
@#define BAD=0
@#endif
@#ifndef RESID
@#define RESID=0
@#endif
@#ifndef STEADY
@#define STEADY=0
@#endif
@#ifndef CHECK
@#define CHECK=0
@#endif
var y i pi pi_c q
@#if RW || BAD == 6 || BAD == 8
    w
@#endif
;
varexo g u e;
parameters omega sigma beta kappa alpha rho_i;
alpha = 0.4;
beta = 0.99;
sigma = 1;
// omega = 1+alpha*(2-alpha)*(sigma*eta-1), eta = 1; kappa = (1-theta)*(1-beta*theta)*(phi+sigma/omega)/theta, theta = 0.75, phi = 3
omega = 1+alpha*(2-alpha)*(sigma*1-1);
kappa = (1-0.75)*(1-beta*0.75)*(3+sigma/omega)/0.75;
rho_i = 0.3;
model(linear);
y = y(+1) -(omega/sigma)*(i-pi(+1))+g
@#if LAG
    + rho_i*i(-1)
@#endif
@#if LONG
    + 0.2*y(-2) - 0.1*i(-2) + 0.4*g(-1)
@#endif
@#if BAD == 1
    + 0.1
@#endif
@#if BAD == 8
    + 0.1*w
@#endif
;
pi =  beta*pi(+1)+kappa*y+u
@#if LONG
    + 0.05*pi(+2)
@#endif
;
pi_c = pi+(alpha/(1-alpha))*(q-q(-1));
q = q(+1)-(1-alpha)*(i-pi(+1))+(1-alpha)*e;
@#if RW
w = w(-1) + u;
@#endif
@#if BAD == 6
w = 1.05*w(-1) + u;
@#endif
@#if BAD == 3
i = 1.5*pi;
@#endif
end;
shocks;
var g; stderr 1;
var u; stderr 1;
var e; stderr 1;
@#if CORR
corr g, u = 0.4;
@#endif
@#if DET
var u; periods 1; values 0.7;
@#endif
end;
@#if EXOSS
initval;
u = 0.5;
g = -0.2;
end;
@#endif
@#if HIST
histval;
q(0) = 0.3;
@#if LAG
i(0) = -0.2;
@#endif
end;
@#endif
planner_objective pi_c^2 + y^2
@#if LONG || LAG || CORR
    + 0.1*i^2 + 0.3*y*pi
@#endif
@#if BAD == 2
    + 0.1*pi
@#endif
@#if BAD == 7
    + 0.1*pi^1.5
@#endif
@#if BAD == 9
    + log(-1)*pi^2
@#endif
;
@#if RESID
resid;
@#endif
@#if STEADY == 2
initval;
y = 0.1;
end;
@#endif
@#if STEADY
steady;
@#endif
@#if CHECK
check;
@#endif
discretionary_policy(irf=@{IRF}, nograph
@#if BAD == 4
    , instruments=(i, q)
@#elseif BAD == 5
    , instruments=(e)
@#elseif BAD != 10
    , instruments=(i)
@#endif
@#if PERIODS
    , periods=@{PERIODS}, drop=20
@#endif
@#if PD == 1
    , planner_discount=beta
@#elseif PD == 2
    , planner_discount=0.97
@#endif
@#if TOL == 1
    , discretionary_tol=1e-12
@#elseif TOL == 2
    , discretionary_tol=1e-3
@#endif
@#if MAXIT
    , maxit=@{MAXIT}
@#endif
@#if OPTS == 1
    , conditional_variance_decomposition=[1 4], ar=3, contemporaneous_correlation
@#elseif OPTS == 2
    , hp_filter=1600
@#elseif OPTS == 3
    , relative_irf, irf_shocks=(u, e)
@#elseif OPTS == 4
    , noprint
@#elseif OPTS == 5
    , order=2
@#elseif OPTS == 6
    , loglinear
@#elseif OPTS == 7
    , qz_criterium=1.2
@#endif
    )
@#if OPTS == 1
    pi y q
@#endif
;
@#if CALLS == 2
discretionary_policy(instruments=(i), irf=@{IRF}, nograph);
@#elseif CALLS == 3
kappa = 0.3;
rho_i = 0.2;
discretionary_policy(instruments=(i), irf=@{IRF}, nograph);
@#elseif CALLS == 4
discretionary_policy(instruments=(i), planner_discount=0.9, irf=@{IRF}, nograph);
@#elseif CALLS == 6
discretionary_policy(instruments=(i), planner_discount=beta, nograph);
@#elseif CALLS == 5
discretionary_policy;
@#endif
@#if AFTER == 1
evaluate_planner_objective;
@#elseif AFTER == 2
stoch_simul(order=1, irf=5, nograph) y i;
@#elseif AFTER == 3
shocks;
var g; stderr 2;
end;
evaluate_planner_objective;
@#elseif AFTER == 4
stoch_simul(irf=@{IRF}, nograph) y i;
@#endif
