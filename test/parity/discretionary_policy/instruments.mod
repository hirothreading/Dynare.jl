/* Written for this folder: a small New Keynesian model with several instruments.
 *   ORDERED=1      the instruments listed in the order of declaration (default: the reverse)
 *   LAGS           which instrument appears with a lag: 0 none, 1 the first declared (r), 2 the second (s), 3 both
 *   ONE=1          a model with one equation only (pydynare's DYNARE_BUGS.md #324); EXTRA=1: the same with a second equation that changes nothing
 *   ONE=2          one equation without lead or lag; 3: with a lag and no lead
 *   IDLE=1         an instrument without effect and without weight: a singular problem
 */
@#ifndef ORDERED
@#define ORDERED=0
@#endif
@#ifndef LAGS
@#define LAGS=0
@#endif
@#ifndef ONE
@#define ONE=0
@#endif
@#ifndef EXTRA
@#define EXTRA=0
@#endif
@#ifndef IDLE
@#define IDLE=0
@#endif
var r x s
@#if !ONE
    pi z
@#endif
@#if EXTRA
    v
@#endif
;
varexo ex eu;
parameters beta kappa sig rz;
beta = 0.98; kappa = 0.2; sig = 0.7; rz = 0.6;
model(linear);
@#if ONE == 2
x = -sig*r - 0.3*s + ex + 0.5*eu
@#elseif ONE == 3
x = 0.4*x(-1) - sig*r - 0.3*s + ex + 0.5*eu
@#elseif ONE
x = 0.5*x(+1) + 0.4*x(-1) - sig*r - 0.3*s + ex + 0.5*eu
@#else
x = x(+1) - sig*(r - pi(+1)) - 0.3*s + z
@#endif
@#if LAGS == 1 || LAGS == 3
    + 0.25*r(-1)
@#endif
@#if LAGS == 2 || LAGS == 3
    - 0.35*s(-1)
@#endif
;
@#if !ONE
pi = beta*pi(+1) + kappa*x + 0.1*s + eu;
z = rz*z(-1) + ex;
@#endif
@#if EXTRA
v = 0.5*v(-1) + 0.1*ex;
@#endif
end;
shocks;
var ex; stderr 0.8;
var eu; stderr 0.5;
end;
@#if IDLE
planner_objective x^2 + 0*r^2;
@#elseif ONE
planner_objective x^2 + 0.2*r^2 + 0.5*s^2;
@#else
planner_objective pi^2 + 0.5*x^2 + 0.2*r^2 + 0.3*(s - 0.1*r)^2;
@#endif
@#if ORDERED
discretionary_policy(instruments=(r, s), irf=8, planner_discount=beta, discretionary_tol=1e-12, nograph);
@#else
discretionary_policy(instruments=(s, r), irf=8, planner_discount=beta, discretionary_tol=1e-12, nograph);
@#endif
