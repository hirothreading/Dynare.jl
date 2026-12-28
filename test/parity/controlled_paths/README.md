# The block `perfect_foresight_controlled_paths` against MATLAB Dynare 7.2

The path of an endogenous variable is imposed in some periods and an exogenous variable is left free in exchange, with
`perfect_foresight_solver` and `perfect_foresight_with_expectation_errors_solver` (option `learnt_in`). Code:
`src/perfectforesight/controlled_paths.jl` and `deterministic_simulation.jl`.

- Reference: MATLAB Dynare 7.2, stock files (`../_common/use_stock_dynare72.m`), MATLAB R2026a, Apple M4 (header of the CSV files).
  Reproduce: `./run_matlab.sh` (about 2 minutes, in a temporary folder). MATLAB may end with exit status 137 after the script has
  finished: the log must have the line `make_fixtures: done`.
- `cases.txt`: the cases, each one `<base>.mod` followed by its lines. `fixtures.csv`: `oo_.endo_simul`, `oo_.exo_simul`,
  `oo_.steady_state`, `oo_.deterministic_simulation` (`error`, `controlled_paths_by_period`, `sim1`, `sim2`) and
  `oo_.pfwee.controlled_paths_by_period`. `info.csv`: messages, status, iterations, homotopy. Sources of the models: `SOURCE.md`.
- `git add -f` for `make_fixtures.m`.

## Tolerance

`|Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)` for every path, the steady state and the largest residual, at the solver's default
`tolf = 1e-5` too: both sides run the same iterations. Status, iterations, homotopy iterations, homotopy share, controlled paths
and informational periods in which they change: exactly. The iterations are not compared for a `model(linear)`: MATLAB solves it in
one step, Dynare.jl by Newton's method (the preprocessor's JSON doesn't tell that a model is linear).

Two exceptions. `rbc_no_effect` (a failure: singular system): the residual of the last iterate is `@test_broken`, the rest is
compared. `ee_endval` has `steady_tolf = 1e-13`: the terminal steady state is solved numerically from the old steady state, where a
derivative that is zero in theory is 0 or rounding, so that MATLAB and Dynare.jl split the static model into different blocks and
stop at different points within the default tolerance (3e-5 apart); at 1e-13 both are at the solution.

## Cases

`suite_*`: Dynare's own tests. `growth_*`: its homotopy tests with the steady state in closed form, also with a first step of the
homotopy below the largest share. `nk_*`, `rbc_*`: the block (one period, a range, first, last and every period, expressions, two
variables, two blocks, two instruments, dates, with other shocks, `histval`, the block after the setup: ignored, a second solver, a
second setup), the algorithms, the options, `endval`, the homotopy, and the failures. `ee_*`: expectation errors.

## Where MATLAB 7.2 fails or is wrong

| Case | MATLAB 7.2 | Dynare.jl |
|---|---|---|
| `rbc_homotopy_share`, `growth_lin`, `growth_marglin`, `growth_ee_lin`, `growth_ee_marglin` | until a first step of the homotopy succeeds, `exo_simul(simperiods,:) = exobase(simperiods,:)` (`perfect_foresight_solver.m`, `homotopy_loop`) removes the shocks on **all** the exogenous variables, not only on the free ones. When that first step is also the last one (`homotopy_max_completion_share` with the default first step), the result, a success, is without them | the same numbers, and a warning |
| `nk_linear_last`, `nk_linear_approximation_last` | index error: `sim1_linear.m` passes `periods` rows of exogenous variables where row `p + maximum_lag` is read | solved (compared with `stack_solve_algo = 1`) |
| `nk_one_simulation_period`, `ee_last_period` | index error with one period to simulate (also the last informational period): `controlled_paths_substitute_stacked_jacobian.m` reads `y(1:2*endo_nbr)` | solved (compared with `stack_solve_algo = 1`) |
| `rbc_tight`, `rbc_tolf_tiny` | index error when the residuals are below `sqrt(eps)` and above `tolf`: `lin_solve.m` returns the scalar 0 | a zero step, as without controlled paths; `rbc_tight` is then solved by the homotopy |
| `nk_period_zero_shock` | index error: a shock in period 0 is looked up in the controlled paths | solved |
| `nk_no_effect_linear` | a singular system (the free variable has no effect on the controlled one) is a success with a residual of 1.9 | a failure (`status = false`) |
| `nk_exclude_free`, `nk_exclude_free_second` | an error that names another variable, or an index error | an error that names the right one |
| `ee_learnt_shock_on_free`, `ee_second_learnt_shock_on_free` | the arguments of the message are in the wrong order | the message in order |
| `nk_beyond_periods`, `nk_dates_no_first_period` | an index error, an error on frequencies | an error that says what is wrong |

`suite_homotopy_*`, `suite_ee_homotopy_*` are `@test_broken`: they need the terminal steady state from the start values of the
`endval` block with `steady_solve_algo = 13` (MATLAB's MEX file `block_trust_region`), which Dynare.jl's solver for 13 doesn't find.

## Preprocessors

The pinned preprocessor accepts `learnt_in` in the block but doesn't write it in the JSON: the expectation-errors setup then stops
with an error (the `ee_*` and `suite_*ee*`, `growth_ee*` cases with a block: `@test_broken`). With Dynare 7.2's preprocessor
(`DYNARE_PREPROCESSOR`) they run.

## Dates plus integers (added 2026-12-28)

The cases `dates_sum_shocks`, `dates_sum_mshocks`, `dates_sum_controlled` and `dates_sum_ee` write periods as a date plus an integer
(`2001Y+2`, `2020Q1+1:2020Q3+1`, `learnt_in=2020Q1+2`) in `shocks`, `mshocks` and `perfect_foresight_controlled_paths` blocks, which the
preprocessor passes on as `dates('2001Y')+2`. Until then Dynare.jl dropped the integer in `shocks` and `mshocks` blocks without a word.
The exogenous paths must be equal to MATLAB's.
