# The block `shock_paths` against MATLAB Dynare 7.2

Temporary and permanent shocks and controlled paths for perfect foresight simulations in one block, whose expressions can refer to other
values of the paths (`initval.x`, `self.x(-1)`, `prev.x(+1)`, `learnt_in(2).x`), with `perfect_foresight_setup`/`_solver` and
`perfect_foresight_with_expectation_errors_setup`/`_solver` (options `learnt_in` and `overwrite`). Code:
`src/perfectforesight/shock_paths.jl`, with `controlled_paths.jl` and `deterministic_simulation.jl`; the repair of the preprocessor's JSON
in `src/preprocessor_json.jl`.

- Reference: MATLAB Dynare 7.2, stock files (`../_common/use_stock_dynare72.m`), MATLAB R2026a, Apple M4 (header of the CSV files).
  Reproduce: `./run_matlab.sh` (about 2 minutes, in a temporary folder; `OUT_DIR` for another output folder). MATLAB may end with exit
  status 137 after the script has finished: the log must have the line `make_fixtures: done`.
- `cases.txt`: the cases, each one `<base>.mod` followed by its lines, with the macro variables of its header. `fixtures.csv`:
  `oo_.endo_simul`, `oo_.exo_simul`, the steady states and initial steady states of `oo_`, `oo_.deterministic_simulation` (`error`,
  `controlled_paths_by_period`, `sim1`, `sim2`), `oo_.pfwee` (`shocks_info`, `terminal_info`, `controlled_paths_by_period`). `info.csv`:
  messages, status, iterations, homotopy. Sources of the models: `SOURCE.md`.
- `git add -f` for `make_fixtures.m`.

## Preprocessors

The preprocessor of DynarePreprocessor_jll (the default) doesn't know the block: with it only the errors are tested, here and in
`test/test_preprocessor.jl`: it passes the lines that it doesn't know on as MATLAB lines, and Dynare.jl gives an error that names the
block and `DYNARE_PREPROCESSOR`; but a line that begins with `var x;` stops the preprocessor itself ("Symbol x declared twice with different types!").

The preprocessor of Dynare 7.2 writes invalid JSON for the block (a quote too many, repaired), and leaves out of it the leads and lags of
`prev.x(...)` and `learnt_in(...).x(...)`: `prev.x(-1)` becomes `prev.x`. They are in the functions that it writes for MATLAB
(`+<model>/shock_paths_<i>.m`), so for a block with one of these scopes it runs a second time, in MATLAB mode and in a temporary folder
(`shock_paths_matlab_expressions`), and an error is raised if the two outputs disagree on the variables.

## Tolerance

- The values of the block (`oo_.exo_simul`, `oo_.exo_steady_state`, `oo_.pfwee.shocks_info` and `terminal_info`): **equal**. Two
  exceptions: `pf_expressions` and `pf_second_setup`, whose values come from the mathematical functions of each language's library (in
  the block, or in the steady state that it reads), 1e-14 relative (`max(1, |MATLAB|)`; here they are equal within 2e-18), and the exogenous variables left free by a controlled path, which are solved for, 1e-9.
- Endogenous paths, steady state, largest residual: `|Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)`, at the default `tolf = 1e-5` too: both
  sides run the same iterations. Status, iterations, homotopy: exactly (iterations not compared for `model(linear)`, `sw_*`, which MATLAB
  solves in one step).
- With a permanent shock the terminal steady state is computed again. `ramst.mod` has it in closed form. The cases `suite_*` and
  `manual_*` compute it numerically, from the old steady state, where a derivative that is zero in theory is 0 or rounding: MATLAB and
  Dynare.jl split the static model into different blocks and stop at different points within the default tolerance (up to 9e-5
  apart), as in `../controlled_paths`; these cases have `steady_tolf = 1e-13`, where both are at the solution.

## Cases

`suite_*`: Dynare's own tests. `manual_*`: the examples of the manual, without the database. `pf_*`: periods, ranges and `end`; ranges that
overlap (the last one counts), stanzas that refer to a later one, several blocks, `overwrite`; periods outside the simulation; every
operator and function of an expression; parameters that change after the block; the block before `steady` and without `steady`; a second
setup and a second solver; dates and sums of a date and an integer; `histval`; the algorithms; the homotopy and the linearizations;
controlled paths; what the preprocessor refuses. `backward_*`: a purely backward model. `ee_*`: expectation errors: leads and lags of
`prev` and `learnt_in(...)`, two blocks learnt in the same period, integers and dates, `overwrite`, references that don't exist. `sw_*`:
Smets and Wouters (2007): policy shocks, a path of the policy rate, news that changes. `nkm_*`: the model of `NKM.mod` without its lower
bound, with the bound as a `max` and as a complementarity condition (`lmmcp`): it binds; a path of the policy rate; expectation errors
with the bound. (With `occbin_constraints`, perfect foresight simulates the model without its constraint, in MATLAB too.)

## Where MATLAB 7.2 fails or surprises

| Case | MATLAB 7.2 | Dynare.jl |
|---|---|---|
| `ee_integer_and_date_block` | "Too many input arguments.": a block with an integer `learnt_in` and one with a date, for the same informational period (`perfect_foresight_with_expectation_errors_setup.m` puts their numbers in one column and the loop takes the column as one index) | both blocks, the integer one first |
| `ee_reference_to_later_information` | `learnt_in(2005Y).x` in a block learnt in 2002: NaN, and the simulation fails | an error that says why |
| `pf_first_period_lag`, `ee_prev_in_first_period`, `ee_reference_before_first_period`, `ee_lead_beyond_the_end`, `backward_end` | index errors | errors that name the variable and the period |
| `pf_beyond_periods`, `pf_period_zero`, `pf_dates_before_first`, `ee_period_before_learnt_in`, `ee_learnt_in_beyond_periods` | periods outside the simulation, or before `learnt_in`, are ignored without a word (a `shocks` block stops) | the same, with a warning |
| `pf_end_of_one_variable`, `pf_range_over_the_end` | when a block has a period `end`, the period after the last one (31 with `periods = 30`) is the terminal condition for every variable of the block | the same |
| `pf_second_setup` | after a setup with a permanent shock, `initval.x` is the terminal value: a second setup applies the shock again | the same |
| `pf_later_stanza` | `self.g` before the stanza of `g`: the steady state, not an error | the same |
| `pf_parameter_changed` | parameters are read at the setup for the shocks, at the block for the controlled paths | the same |
| `pf_options_comma` | `shock_paths(learnt_in=1, overwrite)`: syntax error; the options are separated by a blank | (the preprocessor) |

## Not supported

Values taken from a database (`DATABASE_NAME.VARIABLE_NAME`, `DATABASE_NAME.VARIABLE_NAME(INTEGER)`, with the command `database`), whether
the database is a MATLAB `table` with one row, a `table` with one row per period or a `dseries`: an error. External functions in the
expressions: an error.
