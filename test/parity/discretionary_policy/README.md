# `discretionary_policy`: parity with MATLAB Dynare 7.2

`test_discretionary_policy.jl` runs the cases of `cases.csv` (a `.mod` file and macro definitions) with `dynare()` and compares
with `fixtures.csv`, `info.csv` and `printed.txt`, written by `make_fixtures.m`; it also calls the solver alone on the 98 random
problems of `engine.csv`, written by `make_engine_fixtures.m`. Both scripts run through `run_matlab.sh [script]` (about a minute),
on the stock Dynare 7.2 files. Machine, versions and date: headers of the files. Sources of the models: `SOURCE.md`.

Compared, by name, with `|Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)` (equal infinities and NaN on both sides match):
`oo_.dr.ys`, `oo_.steady_state`, `ghx`, `ghu`, the parameters, `oo_.mean`, `oo_.var`, the variance decompositions, the
correlations, the autocorrelations, the IRFs, `oo_.planner_objective_value`, and the simulation with MATLAB's draws
(`dennis_periods`). What `evaluate_planner_objective` prints is compared line by line (numbers to the 8 printed decimals), and
so are the error messages. The iterations stop at a tolerance of 1e-7 by default, so the rule is not the exact solution: the
port has to make MATLAB's iterations, from MATLAB's start.

## Cases

| Cases | What they cover |
| --- | --- |
| `dennis`, `dennis_resid`, `dennis_steady` | Dynare's `dennis_1.mod`; `resid`, `steady` before the command |
| `dennis_pd_*` | `planner_discount`: a parameter (`dennis`), a number, not given (1: infinite welfare) |
| `dennis_tol*`, `dennis_maxit*` | `discretionary_tol`, `maxit`; `dennis_maxit` stops at the limit, `dennis_maxit_edge` (one more) doesn't |
| `dennis_twice*` | two commands: the second starts from the first solution and keeps `discretionary_tol`; `dennis_twice_irf`: MATLAB keeps `irf` too (below) |
| `dennis_lag*`, `dennis_long*` | the instrument with a lag; lags and leads of two periods and a lagged shock |
| `dennis_corr`, `dennis_rw` | correlated shocks; a unit root |
| `dennis_hist*`, `dennis_det`, `dennis_exoss`, `gali_discretion_2` | what the conditional welfare starts from: `histval`, a deterministic shock, the steady state of a shock |
| `dennis_periods` | a simulation |
| `dennis_evaluate*` | `evaluate_planner_objective` after the command, and after a change of a variance |
| `dennis_stoch_simul`, `dennis_bare_stoch_simul`, `nk_forward_stoch_simul`, `gali3_nonlinear_stoch_simul` | `stoch_simul` after the command: the rule under discretion again |
| `dennis_opts`, `dennis_hp`, `dennis_relative_irf`, `dennis_noprint`, `dennis_qz` | options of `stoch_simul`; `dennis_qz`: an explosive state accepted by `qz_criterium` |
| `two_*` | two instruments, in both orders, with lags of one or both; `two_idle`: a singular problem |
| `one_eq*` | one equation, two instruments; `one_eq_static`: without lead or lag, `one_eq_backward`: without lead |
| `nonlinear*` | a nonlinear model at a nonzero steady state: `steady_state_model` block (complete, partial, wrong, absent), parameter set by the block, auxiliary variable, `order = 1` |
| `nk_forward` | a purely forward-looking model |
| `gali3*`, `gali08_*`, `gali15_*`, `gali_discretion_*` | published models |
| `dennis_constant`, `dennis_linear_objective`, `dennis_nan_weight`, `dennis_explosive`, `dennis_no_free`, `dennis_many_instruments`, `dennis_few_instruments`, `nonlinear_*wrong*`, `nonlinear_no_block` | MATLAB's errors |
| `dennis_twice_bare`, `dennis_order2`, `dennis_loglinear`, `dennis_shock_instrument`, `dennis_no_instruments` | rejected by the preprocessor, in both programs |

## Differences from MATLAB

- `one_eq_lag1_second`, `one_eq_lag2_second`, `one_eq_lag12` (pydynare's `DYNARE_BUGS.md` #324): with one equation and several
  instruments, MATLAB's engine takes the first instrument for the lagged one, whichever is: another rule, without a message.
  Dynare.jl gives the intended rule, compared with MATLAB's for the same model with a second equation that changes nothing.
- `nonlinear_evaluate`: `evaluate_planner_objective` after a `discretionary_policy` without `order = 1`, for a nonlinear model.
  MATLAB stops (no field `ghxx`): `options_.order` is 2 again after the command, and the test for the second-order formulas comes
  before the one for discretion. Dynare.jl uses the linear-quadratic formulas, compared with the model run with `order = 1`.
- `dennis_infinite_weight` (#320): both Sylvester solvers fail; MATLAB stops because the engine leaves `H` unset, Dynare.jl with a
  message of its own.
- `plain_13` of `engine.csv`: `@test_broken`. The iterations neither converge nor diverge; the rounding differences grow from
  1e-16 to 1e-2 in 2000 iterations, and then MATLAB meets a NaN (iteration 2164, info 63) while Dynare.jl goes on to `maxit`
  (3000, info 61). Both fail.
- `dennis_twice_irf`, IRFs: `@test_broken`. MATLAB keeps `irf = 10` of the first command, Dynare.jl's `stoch_simul` takes the
  default (40) when a command doesn't give it. The other cases with two commands give `irf` again.
- `nonlinear_stoch_simul`: `stoch_simul` at order 2 after the command. MATLAB stops (no field `ghs2`), Dynare.jl with the message of
  the test that can't fail in `stoch_simul.m`.
- `dennis_check`: `check` stops in MATLAB too (an index out of bounds, `check.m` needs as many equations as variables).
- Kept as in MATLAB: where the doubling algorithm diverges, the engine's second solver (Hessenberg-Schur) is called with the
  arguments of the first but solves the equation with `H1` in the place of `H1'`. It matters on the way to the solution, and at the
  solution only if `qz_criterium` accepts an explosive one (`dennis_qz`, `accepted_*` in `engine.csv`).
- #322 (the test of the order in `stoch_simul.m` can't fail): MATLAB's `discretionary_policy` called with order 2 gives the
  first-order rule (`order2_gap` in `info.csv`); the preprocessor stops before.
- MATLAB's message for a constant in the model has a typing error ("meeds"), corrected here.
