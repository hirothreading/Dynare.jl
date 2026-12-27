/* Dynare's tests/optimal_policy/RamseyConstraints/test1.mod (toy model of Alichi et al. 2015; see SOURCE.md), with macro
 * switches; the original is C=1, S=3. rplot is cut.
 *   C        the ramsey_constraints block (the list below; 0: no block)
 *   FIRST=1  the block comes before ramsey_model
 *   MCP=1    a complementarity condition on the equation of y instead (Dynare's tests/lmmcp/MCP_ramsey.mod), 2: the tag mcp
 *   S        the solver: 0 lmmcp, 1 stack_solve_algo=7 and solve_algo=10, 2 the default (Newton, no bounds),
 *            3 the lines options_.stack_solve_algo and options_.solve_algo of the original, 4 solve_algo=11 (PATH),
 *            5 lmmcp and linear_approximation, 6 lmmcp and endogenous_terminal_period,
 *            7 lmmcp in the first simulation only (CMD=3)
 *   LINEAR=1 model(linear)
 *   PERIODS, DISCOUNT, PIBAR (the target pi_bar), HIST=0 (no histval), SHOCK=1 (a demand shock in periods 5 to 8)
 *   CMD      what follows the block: 0 perfect foresight; 1 stoch_simul; 2 ramsey_policy (instead of ramsey_model);
 *            3 perfect foresight, then the bound's parameter changes and the simulation is run again;
 *            4 discretionary_policy, 5 osr (both instead of ramsey_model)
 *   WELFARE=1  evaluate_planner_objective at the end
 *   INIT=1   initval at the steady state
 */
@#ifndef C
@#define C=1
@#endif
@#ifndef FIRST
@#define FIRST=0
@#endif
@#ifndef MCP
@#define MCP=0
@#endif
@#ifndef S
@#define S=0
@#endif
@#ifndef PERIODS
@#define PERIODS=50
@#endif
@#ifndef DISCOUNT
@#define DISCOUNT=1.0
@#endif
@#ifndef PIBAR
@#define PIBAR=2.0
@#endif
@#ifndef HIST
@#define HIST=1
@#endif
@#ifndef SHOCK
@#define SHOCK=0
@#endif
@#ifndef CMD
@#define CMD=0
@#endif
@#ifndef LINEAR
@#define LINEAR=0
@#endif
@#ifndef INIT
@#define INIT=0
@#endif
@#ifndef WELFARE
@#define WELFARE=0
@#endif
var i y pi;
varexo e_y e_pi;
parameters beta1 beta2 beta3 lambda1 lambda2 pi_bar low high;
beta1 = 0.6;
beta2 = 0.25;
beta3 = -0.2;
lambda1 = 0.7;
lambda2 = 0.1;
pi_bar = @{PIBAR};
low = 0.5;
high = 2;
@#if LINEAR
model(linear);
@#else
model;
@#endif
@#if MCP == 1
y = beta1*y(-1) + beta2*y(+1) + beta3*(i-pi(+1)) + e_y _|_ i > 0;
@#elseif MCP == 2
[mcp = 'i > 0']
y = beta1*y(-1) + beta2*y(+1) + beta3*(i-pi(+1)) + e_y;
@#else
y = beta1*y(-1) + beta2*y(+1) + beta3*(i-pi(+1)) + e_y;
@#endif
pi = lambda1*pi(+1) + (1-lambda1)*pi(-1) + lambda2*y + e_pi;
end;
@#for POS in [1, 0]
@#if POS == FIRST && C > 0
ramsey_constraints;
@#if C == 1
i > 0;
@#elseif C == 2
i < 2.5;
@#elseif C == 3
0 < i < 2.5;
@#elseif C == 4
i > low^2 - 1.5*low + exp(0);
@#elseif C == 5
y > -1;
@#elseif C == 6
i >= 0;
pi <= high + 0.01;
@#elseif C == 7
i > -100;
@#elseif C == 8
low < i;
y < low/2;
@#elseif C == 9
3 >= i >= 0.5;
pi > 1.2;
y > -1.8;
@#elseif C == 10
i > 0;
i < 2.5;
@#elseif C == 11
i > y;
@#elseif C == 12
i > 0.1*sqrt(-high);
@#elseif C == 13
i < 2 + 0.1*sqrt(-high);
@#elseif C == 14
i > log(high-2);
@#elseif C == 15
i > 3;
@#elseif C == 16
3 < i < 1;
@#elseif C == 17
i < 2;
@#elseif C == 18
i > (high-2)/(low-0.5);
@#endif
end;
@#endif
@#if POS == 1
planner_objective (pi-pi_bar)^2 + y^2;
@#if CMD != 2 && CMD < 4
ramsey_model(planner_discount=@{DISCOUNT});
@#endif
@#if INIT
initval;
i = pi_bar;
pi = pi_bar;
end;
@#endif
@#if HIST
histval;
y(0) = -2.0;
pi(0) = 1.0;
end;
@#endif
@#if CMD != 2 && CMD < 4
steady;
@#endif
@#endif
@#endfor
@#if CMD == 1
shocks;
var e_y; stderr 0.1;
var e_pi; stderr 0.05;
end;
stoch_simul(order=1, irf=0);
@#elseif CMD == 2
shocks;
var e_y; stderr 0.1;
var e_pi; stderr 0.05;
end;
ramsey_policy(order=1, irf=0, planner_discount=@{DISCOUNT});
@#elseif CMD == 4
discretionary_policy(instruments=(i), irf=0, planner_discount=@{DISCOUNT});
@#elseif CMD == 5
osr_params beta1;
osr(irf=0, planner_discount=@{DISCOUNT});
@#else
@#if SHOCK
shocks;
var e_y;
periods 5:8;
values -1.5;
end;
@#endif
@#define RUNS=1
@#if CMD == 3
@#define RUNS=2
@#endif
@#for R in 1:RUNS
@#if R == 2
low = 0.9;
@#endif
perfect_foresight_setup(periods=@{PERIODS});
@#if S == 0
perfect_foresight_solver(lmmcp);
@#elseif S == 1
perfect_foresight_solver(stack_solve_algo=7, solve_algo=10);
@#elseif S == 2
perfect_foresight_solver;
@#elseif S == 3
options_.stack_solve_algo = 7;
options_.solve_algo = 10;
perfect_foresight_solver;
@#elseif S == 4
perfect_foresight_solver(stack_solve_algo=7, solve_algo=11);
@#elseif S == 5
perfect_foresight_solver(lmmcp, linear_approximation);
@#elseif S == 6
perfect_foresight_solver(lmmcp, endogenous_terminal_period);
@#elseif S == 7 && R == 1
perfect_foresight_solver(lmmcp);
@#elseif S == 7
perfect_foresight_solver;
@#endif
@#endfor
@#endif
@#if WELFARE
evaluate_planner_objective;
@#endif
