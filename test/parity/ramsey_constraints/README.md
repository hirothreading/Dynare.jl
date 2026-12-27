# `ramsey_constraints` with perfect foresight: parity with MATLAB Dynare 7.2

`test_ramsey_constraints.jl` runs the cases of `cases.csv` (a `.mod` file and macro definitions) with `dynare()` and compares
with `fixtures.csv` and `info.csv`, written by `make_fixtures.m` (run with `run_matlab.sh`, about 2 minutes) on the stock Dynare
7.2 files. Machine, versions and date: headers of the files. Sources of the models: `SOURCE.md`.

The preprocessor writes the block as complementarity conditions on the planner's first-order conditions, and
`perfect_foresight_solver(lmmcp)` (or `stack_solve_algo=7, solve_algo=10`) solves the problem with bounds. Dynare.jl runs a port of
MATLAB's solver, `lmmcp.m` (`src/perfectforesight/lmmcp.jl`), so both sides make the same iterations and the paths are compared
at `|Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)`, whatever the solver's own accuracy (it stops when its merit function is below
1.1e-16, residuals of about 1e-8; `tolf`, `tolx` and `maxit` don't reach it, in MATLAB either).

Compared, by name: the simulated path and the steady state of every variable (multipliers included), the bounds, the periods in
which each variable is within 1e-6 of a bound, the status, the homotopy iterations and share, the largest residual
(`oo_.deterministic_simulation.error`), the order of the
equations (`M_.dynamic_mcp_equations_reordering`), the welfare, and the decision rules after `stoch_simul` and `ramsey_policy`.

## Cases

| Cases | What they cover |
| --- | --- |
| `zlb_original` | Dynare's `test1.mod`, with its lines `options_.stack_solve_algo = 7; options_.solve_algo = 10;` (Dynare.jl reads them for the perfect foresight solver; a later `steady` without its own `solve_algo` is an error) |
| `zlb_lmmcp`, `zlb_algo10`, `zlb_first` | the same with the option `lmmcp`, with the two options in the command, with the block before `ramsey_model` |
| `zlb_newton`, `nk_newton`, `growth_newton`, `*_none` | the default solver ignores the bounds, in both programs; no block |
| `zlb_equation`, `zlb_tag`, `zlb_both` | the condition on an equation of the model (`_|_`, tag `mcp`), which moves the equations; with a block on another variable |
| `zlb_upper*`, `zlb_two*`, `nk_two` | an upper bound, two bounds |
| `zlb_param`, `nk_param`, `growth_param`, `zlb_change*` | a parameter expression (`growth_param`: a parameter set by `steady_state_model`); the parameter changes between two simulations; `_persistent`: `lmmcp` given in the first one only (it stays on, as in MATLAB) |
| `zlb_y`, `nk_c`, `growth_low`, `growth_c` | a bound on another variable than the instrument |
| `zlb_i_pi`, `zlb_i_y`, `zlb_three*`, `nk_r_n`, `nk_hist` | several bounded variables |
| `zlb_far`, `nk_far`, `zlb_minus_inf`, `zlb_nan` | bounds that never bind, are infinite, or NaN |
| `zlb_terminal`, `zlb_negative_target`, `zlb_at_steady`, `nk_endval*` | the terminal steady state beyond a bound or at it: `steady` ignores the bounds, and the last periods go from the bound to it (`nk_endval_binds`: MATLAB fails, with a homotopy share of 0.63) |
| `*_10` | below 100 unknowns, where `lmmcp.m` takes another step |
| `zlb_shock*`, `nk_zlb`, `nk_big`, `growth_hist` | shocks, `histval`, a bound that binds from later on or in several spells |
| `nk_errors` | `perfect_foresight_with_expectation_errors_solver(lmmcp)` |
| `*_welfare` | `evaluate_planner_objective` after the simulation |
| `nk_newton_first`, `nk_twice`, `nk_max_twice` | a second solver command starts from what the first left: the unconstrained solution, the solution, a partial simulation (whose shocks, 66% of the full ones, are then simulated in full: status 1) |
| `nk_max*`, `growth_max*` | the utility as the objective (below) |
| `zlb_empty`, `zlb_complex_*`, `zlb_path`, `zlb_terminal_period`, `zlb_linear_*` | failures and refusals |
| `zlb_twice_i`, `zlb_two_lines`, `zlb_not_constant`, `zlb_linear_model`, `zlb_discretionary_policy`, `zlb_osr` | what the preprocessors (all three) reject: two conditions on a variable, a bound that is a variable, `model(linear)` with the block, the block without `ramsey_model` or `ramsey_policy` |
| `cross*` | a model without a planner whose conditions exchange its equations (the order of the equations for the solver) |
| `backward`, `forward` | Dynare's tests of `lmmcp` on models without leads, without lags (`forward`: `@test_broken`, Dynare.jl can't build a model without lags, whatever the command) |
| `zlb_stoch_simul*`, `zlb_ramsey_policy` | the block has no effect on them, in both programs |

## The sign: write the objective as a loss

At a lower bound the complementarity problem asks for a first-order condition `>= 0`, the condition of a **minimum**. Dynare's
`test1.mod` has a loss as its objective, and works. The manual describes the planner's problem as a maximization, and with a
utility as the objective (`ln(c)-...`) the same bound asks for the wrong sign. In MATLAB, and in Dynare.jl which follows it:

- `nk_max`, `growth_max*`: the simulation fails as soon as the bound matters ("Failed to solve perfect foresight model");
- `nk_max_two` (two bounds): it succeeds, with **the interest rate at its upper bound** in the periods in which the lower one
  should bind (`nk_two`, the same model with the loss).

Neither program can tell a loss from a utility. With minus the utility as the objective the results are the right ones; the
sign of the multipliers and of the welfare changes.

## Differences from MATLAB

- A bound that isn't a real number (`zlb_complex_*`: `0.1*sqrt(-2)`): MATLAB computes with complex numbers and reports a failed
  simulation; Dynare.jl raises an error that names the bound.
- `lmmcp` with `linear_approximation` (`zlb_linear_approximation`): MATLAB stops on an unset field; Dynare.jl says that the two
  options exclude each other. With `model(linear)` and no bound (`zlb_linear_no_bound`) MATLAB stops in the same way; Dynare.jl
  solves the problem (compared with `zlb_linear_no_bound_newton`).
- With a discount factor below 1 and no `initval`, `steady` stops at its tolerance on both sides, 4.6e-9 apart (discount factor
  0.98: `i` is 2 - 6.2e-9 in MATLAB, 2 + 2.9e-9 in Dynare.jl, 2 exactly), probably from the numerical Jacobian of
  `dyn_ramsey_static.m`; the bounds play no part. The cases with a discount
  factor (`zlb_welfare`, `zlb_ramsey_policy`) start `steady` at the steady state (`INIT=1`).
- Where the model gives complex numbers on the way (the log of a negative number), MATLAB's solver goes on in complex
  arithmetic; Dynare.jl's sees NaN and gives up the step of the homotopy. Seen in the failing `growth_max*` only, whose
  paths, homotopy steps and status are the same; their `error` is NaN in Dynare.jl and a number in MATLAB (`@test_broken`).
- `zlb_empty` (a lower bound above the upper one: no solution): `error` is not compared. It belongs to the solver's last iterate of a failed
  simulation, 2^-25 in MATLAB and 5 * 2^-28 in Dynare.jl: it looks like rounding of large numbers (not traced).
- `solve_algo=11` (PATH): MATLAB needs the user's copy of PATH, Dynare.jl the package PATHSolver
  (`zlb_path`: an error without it, compared with MATLAB's `lmmcp` path at 1e-5 where it is loaded, as in `Pkg.test()`).
