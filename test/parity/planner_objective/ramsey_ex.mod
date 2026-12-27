/* The Ramsey example of Juillard, Michel (2011): User manual for optimal policy package, MONFISPOL FP7
 * project SSH-225149, Deliverable 1.1.2, as in Dynare's test suite (tests/optimal_policy/Ramsey/ramsey_ex.mod,
 * ramsey_ex_initval.mod, ramsey_ex_initval_AR2.mod, ramsey_ex_aux.mod, ramsey_histval.mod and
 * tests/deprecated/ramsey_ex.mod; see SOURCE.md), in one file with macro switches. Model, blocks and start values are
 * those of test/parity/ramsey_steady/ramsey_ex.mod (find_c.m replaced by Newton steps written out).
 *   BLOCK=1   steady_state_model conditional on the instrument r (otherwise: numerical, from initval)
 *   AR2=1     technology in logs with a second lag: a multiplier gets an auxiliary variable (lead)
 *   EXOLAG=1  u(-1) in the technology process (exogenous auxiliary variable)
 *   AUX=1     the extra variables with leads and lags of ramsey_ex_aux.mod
 *   ORDER     order of stoch_simul (default 1); OPTS=1: periods=300, 2: pruning, 3: loglinear, 4: qz_criterium=1.055 (the root
 *             0.95 of a then counts as a unit root), 5: qz_criterium=1.05 (the root is at the limit)
 *   HIST=1    histval: a(0)=-0.02 (and u(0)=0.01 with EXOLAG); the variables not given are 0, not at their steady state
 *   POLICY=1  the deprecated ramsey_policy command instead of stoch_simul and evaluate_planner_objective;
 *             2: with steady before it, which sees the instruments only from the ramsey_policy command on
 *   SEQ=1..3  the commands of ramsey_histval.mod, up to the first, second and third evaluate_planner_objective
 *   AFTER     what changes between stoch_simul and evaluate_planner_objective: 1: the shocks' variance; 2: histval;
 *             3: a parameter of the objective; 4: initval of the shock and steady; 5: a period-1 shock
 *             6: 1 again, after a first evaluate_planner_objective and a second stoch_simul
 *   RW=1      a random walk beside the model (a nonstationary state variable; with BLOCK)
 *   PERIODS=1 evaluate_planner_objective(periods=200, drop=20)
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
@#ifndef R0
@#define R0=1
@#endif
@#ifndef ORDER
@#define ORDER=1
@#endif
@#ifndef OPTS
@#define OPTS=0
@#endif
@#ifndef HIST
@#define HIST=0
@#endif
@#ifndef POLICY
@#define POLICY=0
@#endif
@#ifndef SEQ
@#define SEQ=0
@#endif
@#ifndef AFTER
@#define AFTER=0
@#endif
@#ifndef RW
@#define RW=0
@#endif
@#ifndef PERIODS
@#define PERIODS=0
@#endif
var pai, c, n, r, a
@#if RW
    , w
@#endif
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
@#if RW
w = w(-1) + u;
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
@#if RW
w = 0;
@#endif
@#if AUX
junk_endo_backward=c;
junk_endo_forward=c;
junk_expectation=c;
junk_exo_backward=0;
junk_exo_forward=0;
@#endif
end;
@#endif
@#if SEQ == 0
@#if HIST
histval;
a(0) = -0.02;
@#if EXOLAG
u(0) = 0.01;
@#endif
end;
@#endif
shocks;
var u; stderr 0.008;
end;
planner_objective(ln(c)-phi*((n^(1+gamma))/(1+gamma)));
@#if POLICY
@#if POLICY == 2
steady;
@#endif
@#if BLOCK || POLICY == 2
ramsey_policy(planner_discount=0.99, instruments=(r), order=@{ORDER}, irf=0, nograph) c n;
@#else
ramsey_policy(planner_discount=0.99, order=@{ORDER}, irf=0, nograph);
@#endif
@#else
ramsey_model(planner_discount=0.99, instruments=(r));
steady;
@#if OPTS == 0
stoch_simul(order=@{ORDER}, irf=0, nograph);
@#endif
@#if OPTS == 1
stoch_simul(order=@{ORDER}, irf=0, nograph, periods=300);
@#endif
@#if OPTS == 2
stoch_simul(order=@{ORDER}, irf=0, nograph, pruning);
@#endif
@#if OPTS == 3
stoch_simul(order=@{ORDER}, irf=0, nograph, loglinear);
@#endif
@#if OPTS == 4
stoch_simul(order=@{ORDER}, irf=0, nograph, qz_criterium=1.055);
@#endif
@#if OPTS == 5
stoch_simul(order=@{ORDER}, irf=0, nograph, qz_criterium=1.05);
@#endif
@#if AFTER == 1
shocks; var u; stderr 0.02; end;
@#endif
@#if AFTER == 2
histval; a(0) = 0.01; end;
@#endif
@#if AFTER == 3
phi = 1.1;
@#endif
@#if AFTER == 4
initval; u = 0.01; end;
steady;
@#endif
@#if AFTER == 5
shocks; var u; periods 1; values 0.01; end;
@#endif
@#if AFTER == 6
evaluate_planner_objective;
shocks; var u; stderr 0.02; end;
histval; a(0) = 0.01; end;
stoch_simul(order=@{ORDER}, irf=0, nograph);
@#endif
@#if PERIODS
evaluate_planner_objective(periods=200, drop=20);
@#else
evaluate_planner_objective;
@#endif
@#endif
@#else
histval;
u(0) = 1;
a(0) = -1;
end;
shocks;
var u; stderr 0.008;
var u;
periods 0, 1;
values 1, 1;
end;
planner_objective(ln(c)-phi*((n^(1+gamma))/(1+gamma)));
ramsey_model(planner_discount=0.99, instruments=(r));
stoch_simul(order=1, irf=0, nograph);
evaluate_planner_objective;
@#if SEQ > 1
stoch_simul(order=2, irf=0, nograph);
evaluate_planner_objective;
@#endif
@#if SEQ > 2
initval;
r = 1;
end;
histval;
u(0) = 0;
a(0) = 0;
end;
shocks(overwrite);
var u; stderr 0.008;
end;
stoch_simul(order=1, irf=0, nograph);
evaluate_planner_objective;
@#endif
@#endif
