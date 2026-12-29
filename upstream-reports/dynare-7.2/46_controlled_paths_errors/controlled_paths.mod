// perfect_foresight_controlled_paths where the solver stops with an unrelated error.
//   CASE=1: linear model, a path in the last period;  CASE=2: one simulation period;  CASE=3: a shock in period 0 (the initial condition);
//   CASE=4: tolf=1e-10;  CASE=5: homotopy_exclude_varexo with the free variable in the second place;  CASE=6: the same in the first place;  CASE=0: runs.
// ALGO: stack_solve_algo.
@#ifndef CASE
@#define CASE = 0
@#endif
@#ifndef ALGO
@#define ALGO = 0
@#endif
var y pie r a;
varexo e_a e_u e_r;
parameters beta kappa sigma phi rho pistar rbar;
beta = 0.99; kappa = 0.1; sigma = 1; phi = 1.5; rho = 0.9; pistar = 0.5; rbar = 1;
@#if CASE == 1
model(linear);
@#else
model;
@#endif
y = y(+1) - (r - rbar - pie(+1))/sigma + a;
pie - pistar = beta*(pie(+1) - pistar) + kappa*y + e_u;
r = rbar + pistar + phi*(pie - pistar) + e_r;
@#if CASE == 4
a = rho*a(-1) + e_a - 0.1*a^3;
@#else
a = rho*a(-1) + e_a;
@#endif
end;
initval;
y = 0; pie = pistar; r = rbar + pistar; a = 0;
end;
steady;
@#define P = 20
@#if CASE == 2
@#define P = 1
@#endif
perfect_foresight_controlled_paths;
@#if CASE == 1
exogenize r; periods 20; values 1.2; endogenize e_r;
@#elseif CASE == 2
exogenize r; periods 1; values 1.2; endogenize e_r;
@#else
exogenize r; periods 2:4; values 1.2; endogenize e_r;
@#endif
end;
shocks;
@#if CASE == 3
var e_a; periods 0:1; values 0.1;
@#else
var e_a; periods 1; values 0.1;
@#endif
end;
perfect_foresight_setup(periods=@{P});
@#if CASE == 4
perfect_foresight_solver(tolf=1e-10, stack_solve_algo=@{ALGO});
@#elseif CASE == 5
perfect_foresight_solver(homotopy_exclude_varexo=(e_a, e_r));
@#elseif CASE == 6
perfect_foresight_solver(homotopy_exclude_varexo=(e_r));
@#else
perfect_foresight_solver(stack_solve_algo=@{ALGO});
@#endif
verbatim;
fprintf('CHECK CASE @{CASE}, stack_solve_algo=@{ALGO}: status %d, largest residual %.1e\n', oo_.deterministic_simulation.status, oo_.deterministic_simulation.error);
end;
