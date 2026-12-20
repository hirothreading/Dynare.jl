# Perfect foresight (`perfect_foresight_setup`, `perfect_foresight_solver`, `simul`, `..._with_expectation_errors_*`, `extended_path`): MATLAB Dynare 7.2 reference fixtures

Targets for the deterministic side of `PORTING_STATUS.md` (phase 2). Nothing here is typed by hand:
every number in the CSV files was written by `make_fixtures.m` running MATLAB Dynare **7.2**.

* Reference: MATLAB Dynare 7.2 (`/Applications/Dynare/7.2-arm64`), MATLAB R2026a, Apple M4 (machine in
  the header line of every CSV). 88 cases, about 50 s of MATLAB (sum of the case times: 46 s).
  Reproduce: `./run_matlab.sh make_fixtures` (waits while another MATLAB runs, works on copies in a
  temporary folder, writes here).
* Needs `git add -f`: `make_fixtures.m` (`test/.gitignore` ignores `*.m`). The `.csv` files are
  covered by the `test/parity/**` negation rule of the root `.gitignore`; so is the `.mat` file in
  `variants/` (checked with `git check-ignore`).
* MATLAB prints "MATLAB is exiting because of fatal error" (exit status 137) **after** the script has
  finished and written everything (`make_fixtures finished: 88 cases`). It happened on every run of this script (about ten runs while
  building it); ignore it, but check that the log starts with "Starting Dynare" and has the "finished" line. The logs of
  the final run were checked after the lead's warning about a truncated `run.log` (complete, 88 `CASE` lines, no stray run).
* Each case's `.mod` is in `variants/<case>.mod` (the model `pf_rbc.mod` plus the tail that defines the
  case), so Dynare.jl can run exactly the same file. The four survey models and the lmmcp model are in
  this folder (`Ramsey_Cass_Koopmans.mod`, `Solow_SS_transition.mod`, `Solow_nonstationary.mod`,
  `Stock_SIR_2020.mod`, `pf_lmmcp.mod`), cleaned of `resid;`, `rplot`, `check;`, native
  `shock_vals_*` assignments and the stray `g_initial=0.02;` (see "Cleaning" below; the final files
  contain no `native` statement in the preprocessor JSON, checked with `json=parse onlyjson`).

## Surprises (read first)

1. **`tolf`, `tolx`, `maxit` reach Dynare.jl under other names, so they are ignored.** The 7.2
   preprocessor binary writes them (the 7.0 jll that Dynare.jl uses is assumed to do the same: not run) to the JSON as `dynatol.f`, `dynatol.x`, `simul.maxit` (checked on
   `variants/o03`, `o01`: `{'dynatol.f': 1e-08}`, `{'simul.maxit': 1}`; the `perfect_foresight_setup`
   `endval_steady` becomes `simul.endval_steady`, `first_simulation_period` becomes
   `simul.first_simulation_period`, `homotopy_*` becomes `simul.homotopy_*`, `steady_*` becomes
   `simul.steady_*`). `PerfectForesightOptions` (`src/perfectforesight/perfectforesight.jl:62-78`) tests
   for `"maxit"`, `"tolf"`, `"tolx"`, so none of the three ever matches (static reading, Julia not run).
   The `"tolx"` branch also assigns `tolf` (lines 75-76).
2. **Default tolerance is loose: the default-option paths are only accurate to about 1e-4.** The stopping
   rule is on the residual alone (`tolf = 1e-5`), so a Newton step that lands at a residual of 5.6e-6 stops.
   Maximum absolute difference between the default path and the `tolf=1e-10` path (`t_*`): `s01` 9.8e-5, `s02` 1.9e-4,
   `s09` 1.0e-5, `s08` 1.9e-6, `s04` 7e-9, `g01` 5e-10, `g02` 9.9e-5, `g03` 4e-9. Compare Dynare.jl with MATLAB at the
   **default** options only with a tolerance of about 3e-4 (and only if Dynare.jl stops at the same iteration);
   the `t_*` cases are the tight targets (1e-8 or better expected). `g02` (`Solow_SS_transition`) is purely backward: MATLAB takes the
   `sim1_purely_backward` branch (`perfect_foresight_solver_core.m:167`), which reports no iteration count (`NaN`); its error is 1e-5 with `tolf=1e-5` and `1e-10` alike
   (I did not read `sim1_purely_backward` further).
3. **`endval` without a following `steady` gives a terminal condition equal to the *initial* steady
   state, with the endval exogenous values over the whole path** (`s05`): the path of `k` rises from
   11.08 to 19.9 in period 101 and falls back to 11.08 in period 102. It converges (error 1.4e-9) and
   the status is 1. With `steady` after `endval` (`s04`) or with the `endval_steady` option (`s06`) the
   terminal condition is the new steady state (k = 11.257). MATLAB recomputes the final steady state in
   `perfect_foresight_solver` only if `endval_steady` is set, or shock paths exist, or the terminal
   columns satisfy the static model within `simul.steady_tolf`.
4. **Without `steady`, MATLAB's terminal condition is the `initval` point, and that point must be a steady state.**
   `s10` (`initval` with every endogenous variable at 0.9 x its steady value, `A = 1`, no `steady`) and `s11` (`initval` of `A` only;
   `oo_.steady_state` is then zero and `c/c(+1)` is 0/0) both **fail** in MATLAB (status 0, 51 iterations,
   10 homotopy steps, `Matrix is singular` warnings). Their `A` is 1 (checked in `setup_exo.csv`); the cause of `s10`'s failure
   was not diagnosed (a terminal condition 10% off the steady state, with `h` and `y` moved too). `s10b` (`initval` at the *exact*
   steady-state values, no `steady`, with the `s01` shocks) converges and equals `s01` (status 1, error 5.6e-6, 4 iterations):
   it is the target for survey bug 3.3 (the four survey models fail in Dynare.jl without `steady`; they converge in MATLAB, `g01-g04`
   status 1). The model-level cause in Dynare.jl is `get_dynamic_terminalvalues` (`perfectforesight.jl:447-465`).
5. **Homotopy can return `status = 1` with an incomplete shock** (`h06`, `h07`: `homotopy_linearization_fallback`
   with `homotopy_max_completion_share=0.5` ends with `homotopy_completion_share = 0.5`, status 1 and a
   residual of 0.24 / 0.10). `h09` (marginal fallback with a 0.05 step) stops at share 0.5999. Dynare.jl has
   no homotopy at all (the `homotopy` field of `PerfectForesightOptions` is stored and never read).
6. **Without homotopy 7.2 fails where the default succeeds**: with `maxit=3` the direct solve fails
   (`h02`, status 0) and the default homotopy path succeeds in 68 iterations (`h01`, share 1);
   `homotopy_min_step_size=0.1` (`h04`) and `homotopy_exclude_varexo=(A)` (`h08`) fail (status 0).
   Direct solve with enough iterations: 6 iterations (`h00`).
7. **Solver algorithms available without extra software**: `stack_solve_algo` 0, 1, 2, 3, 6, 7, 8 ran
   (8 = ParU works on this install). 4 and 5 raise "you must use stack_solve_algo={0,1,2,3,6,7,8,9,10}
   when not using block nor bytecode option"; 9 and 10 fail loading PARDISO (`pardiso_init.mexmaca64`
   dlopen error: no PARDISO on this machine); 11 is rejected ("must be between 0 and 10"). Paths from
   1, 2, 3, 6, 7 differ from the default by 3e-6 to 1e-4 (different termination rules: tolx for 1 and 6); 8 equals the default to 9e-15.
8. **`perfect_foresight_solver` before `perfect_foresight_setup` is a preprocessor error** (`s17`: "A
   'perfect_foresight_setup' command must come before 'perfect_foresight_solver'"); `simul(periods=...)`
   works and prints a deprecation warning (`s12`: same path as `s01`, to the last digit). `datafile=` accepts only `.m`, `.mat`, `.xls`, `.xlsx` in 7.2
   (a `.csv` gives "Can't find datafile: pf_s01_path.{m,mat,xls,xlsx}"): `s13` reads `variants/pf_s01_path.mat`; `variants/pf_s01_path.csv` is the same data for the
   Julia side, not read by MATLAB. `s13` equals `s01` to the last digit (2 iterations).
9. **`perfect_foresight_with_expectation_errors_*` and `extended_path` are not in the Dynare.jl parser at all**
   (`DynareParser.jl:343` raises "Unrecognized statement"), and `shocks(learnt_in=...)`/`endval(learnt_in=...)`
   would be parsed as plain `shocks`/`endval` (the field `learnt_in` is never read: grep finds nothing in `src/`).
10. **Extended path (order 0) can fail to converge in the middle of a run and returns NaN columns**
    (`x03`: 20 periods; "No convergence of the (stochastic) perfect foresight solver (in period 12)", columns
    from 11 on are NaN, `oo_.extended_path.status = 0`). `x01` (10 periods) converges. Run-to-run
    reproducibility depends on the seed: `ep.set_dynare_seed_to_default` is 1, but the draws still
    come from MATLAB's generator: the shocks are recorded in `exo.csv` so Julia can replay them.

## Files

| File | Content |
|---|---|
| `cases.csv` | one row per case: statements after the model, run status, message, `oo_.deterministic_simulation.status/error/iterations/homotopy_iterations/homotopy_completion_share`, columns of `oo_.endo_simul`, max abs difference to `s01`, whether the path is stored, seconds |
| `paths.csv` | `oo_.endo_simul` (`case,variable,column,value`; column 1 = initial, last = terminal). Stored for converged cases of groups s,e,g,l,t,x (all variables), for `h` cases (`k`,`c` only) and for `o` cases that differ from `s01` by more than 1e-3; the others (within 1e-3 of `s01`) have `max_abs_diff_vs_s01` in `cases.csv` |
| `exo.csv` | `oo_.exo_simul` for the extended-path and expectation-error cases (groups x and e only) (the recorded shocks, to replay them) |
| `setup_endo.csv`, `setup_exo.csv` | `oo_.endo_simul` and `oo_.exo_simul` right after `perfect_foresight_setup`, before the solver (groups s and g): the initial guess, shock paths, `mshocks`, `endval`, `histval` handling |
| `terminal.csv` | first, second, last column of `oo_.endo_simul` after the run, `oo_.steady_state` and `oo_.initial_steady_state` per variable |
| `pfwee_terminal_info.csv`, `pfwee_shocks_info.csv` | `oo_.pfwee.terminal_info` (exogenous x informational period) and `oo_.pfwee.shocks_info` (exogenous x real period x informational period 1,3,4,5,6) |
| `variants/*.mod` | the exact `.mod` of each case (for `g*`/`t_g*` the model file, with `perfect_foresight_solver(tolf=1e-10)` for `t_g*`); `variants/pf_s01_path.mat` is the datafile of `s13` (the `s01` path: `datafile=pf_s01_path`) |
| `pf_rbc.mod` | base model: RBC with labour, `varexo e u A`, a complete `steady_state_model` that depends on `A` |
| `pf_lmmcp.mod` | tiny model with a bound: `x = rho_x*x(-1)+phi_x*x(+1)+e _|_ x > -0.01` |
| `Ramsey_Cass_Koopmans.mod`, `Solow_SS_transition.mod`, `Solow_nonstationary.mod`, `Stock_SIR_2020.mod` | DSGE_mod copies (cleaned) |

Tolerances: the `t_*` paths converge to a residual of 1e-10 or better (`g02`: 1e-5), so 1e-8 absolute is a fair
comparison for them; for default-option cases and other `stack_solve_algo` values 3e-4 (surprise 2).
`s12` (`simul`), `s13` (datafile), `s07` (`endval_steady_nocheck`) equal `s01`/`s06` exactly; `s06` and `s04` differ by 1.6e-5.
Statuses, iteration counts and homotopy counts are exact integers in MATLAB; matching them needs the
same Newton algorithm and the same homotopy bookkeeping, so they are listed as targets, not
tolerance-bound.

## Cases

Groups (id prefix):

* `s` scenarios on `pf_rbc.mod`: `s01` temporary shocks (e in period 1, u in period 2), `s02` multi-period
  shocks (`periods 1:3, 10`), `s03` `mshocks` (A x 1.05 in period 5), `s04` permanent shock `endval` + `steady`,
  `s05` `endval` without `steady`, `s06` `endval_steady` option, `s07` `endval_steady` + `endval_steady_nocheck`,
  `s08` permanent shock + temporary shock, `s09` `histval`, `s10` `initval` at 0.9 x steady without `steady`, `s10b` `initval` at the steady values without `steady` (plus `s01`'s shocks), `s11` `initval` of `A` only,
  no `steady`, `s12` `simul`, `s13` `datafile=`, `s14` dates (`first_simulation_period=2020Q1`,
  `last_simulation_period=2024Q4`), `s15` no `periods` (error), `s16` shock after the last period (error),
  `s17` solver without setup (error, preprocessor). Every case with a plain `steady;` starts with `initval; A = 1; end;`
  (the base model's `A` defaults to 0 and the steady-state formulas divide by it: "The steady state has NaNs or Inf").
* `o` options of `perfect_foresight_solver` on `s01` (table below).
* `h` homotopy on a permanent shock A: 1 to 2 (`endval`), mostly with `maxit=3`.
* `t` tight references: `s01`, `s02`, `s04`, `s08`, `s09` and `g01-g03` with `tolf=1e-10` (`t_g01` needs 3 homotopy iterations: its direct solve fails at the tight tolerance within `maxit=50`; the others take 1).
* `g` the four DSGE_mod models (the paths at default options).
* `l` lmmcp on `pf_lmmcp.mod` (two-sided bounds from the `_|_` syntax).
* `e` expectation errors: `e01` `shocks(learnt_in=1)` + `shocks(learnt_in=3)`, `e02` `endval(learnt_in=5)`, `e03`
  `shocks(learnt_in=1)`, `shocks(learnt_in=2)` with `add`, and `endval(learnt_in=6)`.
* `x` extended path: `x01` order 0 (10 periods, `solver_periods=60`), `x02` order 1 (8 periods, `solver_periods=40`),
  `x03` order 0, 20 periods (no convergence).

### Option table (`perfect_foresight_solver` in 7.2)

"Covered" = a case in `cases.csv`. Defaults from `default_option_values.m` / `perfect_foresight_solver.m`.

| Option | Default | Covered | Result |
|---|---|---|---|
| `maxit` | 50 (`simul.maxit`) | `o01` (1), `o02` (5), `h01..` (3) | `o01` status 0 after 2 iterations + 10 homotopy steps; `o02` same as default |
| `tolf` | 1e-5 (`dynatol.f`) | `o03` (1e-8), `o04` (1e-2), `t_*` (1e-10) | `o04`: path 0.31 away from `s01`, error 0.009, 3 iterations |
| `tolx` | 1e-5 (`dynatol.x`) | `o05` (with `stack_solve_algo=1`) | LBJ's criterion is `tolx`: error 5e-15 |
| `noprint`, `print` | print | `o06`, `o07` | no effect on results |
| `stack_solve_algo` | 0 | 0-11 (`o10..o21`) | table above (surprise 7) |
| `solve_algo` (with `stack_solve_algo=7`) | 4 | 9, 1, 0, 3 (`o22..o25`) | 9 and 1 match `s01` (`stack_solve_algo=0`) exactly; 0 and 3 differ from it by 1e-4 (and 7 with the default `solve_algo` by 1e-4 too) |
| `robust_lin_solve` | false | `o30` | same as default |
| `allow_nonfinite_values` | false | `o31` | same |
| `check_jacobian_singularity` | false | `o32` | same |
| `preconditioner` | `first_iter_lu` | `first_iter_lu` (`o40`, `o43`), `block_diagonal_lu` (`o41` error: too small a problem, `o41b` with `block_diagonal_lu_maxlu=300`, `o44` with `block_diagonal_lu_nperiods=10`), `incomplete_lu` (`o42`) | errors and convergence as recorded |
| `iter_tol`, `iter_maxit`, `gmres_restart` | see manual | `o45` | converges, 4 iterations |
| `block_diagonal_lu_nlu`, `_relu` | | not covered | |
| `linear_approximation` | false | `o50` | ssa 0: one linear solve, error 2.7e-16; the path equals `o04`'s (`tolf=1e-2` stops after the first Newton step = the linearisation; max difference 9e-14) and is 0.31 from the nonlinear one, against a response of `k` of 2.0 (15%) |
| `endogenous_terminal_period` | false | `o51` | same path as default (`T` stays 102) |
| `lmmcp` | false | `o52` (model without bounds), `l01` (with bounds), `g04` | `o52` converges; `l01` converges (1e-9) |
| `markowitz`, `minimal_solving_periods` | 0.5, 1 | `o53` (bytecode-only options: accepted, no effect without bytecode) | same as default |
| `no_homotopy` | off | `o54`, `h02` | as above; `o55` (`no_homotopy` + `homotopy_initial_step_size`) is an error |
| `homotopy_initial_step_size` | 1 | `h03` (0.5) | 67 homotopy iterations |
| `homotopy_min_step_size` | 1e-3 | `h04` (0.1) | fails (status 0, 4 iterations) |
| `homotopy_step_size_increase_success_count` | 3 | `h05` (0) | 67 iterations |
| `homotopy_max_completion_share` | 1 | `h06`, `h07`, `h09` | share = 0.5 / 0.5 / 0.5999 |
| `homotopy_linearization_fallback` | off | `h06` | status 1, share 0.5 |
| `homotopy_marginal_linearization_fallback` | off | `h07`, `h09` (0.05) | status 1 |
| `homotopy_exclude_varexo` | none | `h08` (A) | fails (status 0) |
| `steady_solve_algo`, `steady_tolf`, `steady_tolx`, `steady_maxit`, `steady_markowitz` (JSON `simul.steady_*`) | the steady defaults at default time | `o56` (with `endval_steady`) | converges (error 4.5e-7); path identical to `s06` (max difference 0): with a complete `steady_state_model` they change nothing |
| `bytecode`, `block` models | off | not covered (no block/bytecode models here) | `stack_solve_algo` 4/5 untested with them |
| `perfect_foresight_setup`: `periods`, `datafile`, `first_simulation_period`, `last_simulation_period`, `endval_steady`, `endval_steady_nocheck` | | `s01`, `s13`, `s14`, `s06`, `s07` | as recorded |
| `shock_paths`/`endval` mixed, `homotopy_*` with endval | | `h*` | |

(`max_abs_diff_vs_s01` for `o56` compares different scenarios (it is `s06`'s endval case); use its difference to `s06`, 0.)

## Algorithm (7.2 sources: `matlab/perfect-foresight-models/`)

* `perfect_foresight_setup` → `make_ex_.m` (`oo_.exo_simul` = `exo_steady_state` repeated; for `endval`
  the lag row uses `initial_exo_steady_state`; deterministic shocks: `shocks` = level, `mshocks` = multiple of the
  steady state (`multiply_steady_state`), errors for a shock after the terminal period, or dates without both
  first and last simulation period) and `make_y_.m` (`oo_.endo_simul` = `oo_.steady_state` repeated; the lag column is
  `initial_steady_state`; with no steady and no `initval` the steady state is zero; with an `initval` and no steady
  the terminal condition is the `initval` point; `histval` replaces the first columns).
* `perfect_foresight_solver`: checks arguments (`stack_solve_algo` 0..10; without block/bytecode only 0-3, 6-10),
  recomputes the final steady state (surprise 3), then **homotopy loop (7.2)**: tries the full shock
  (share 1); if it fails (`status = 0`), it divides the shock into steps (`homotopy_initial_step_size`=1,
  `min_step_size`=1e-3, step doubling after `step_size_increase_success_count`=3 successes, `exclude_varexo`,
  fallbacks to a linearised step at `max_completion_share`) and iterates until the share reaches
  `max_completion_share`; `oo_.deterministic_simulation` = `status, error, iterations, homotopy_iterations,
  homotopy_completion_share`. Core solves: `sim1` (stack, Newton, `stack_solve_algo` 0-3, 6-10; `solve_algo`
  with 7) and `sim1_lbj` (1, 6). `lmmcp.status` sets `stack_solve_algo=7`, `solve_algo=10`; `linear_approximation`
  only for `stack_solve_algo` 0 and 7; `endogenous_terminal_period` only for 0.
* `perfect_foresight_with_expectation_errors_setup/_solver`: from `shocks(learnt_in=...)` and `endval(learnt_in=...)`
  build `oo_.pfwee.terminal_info` / `shocks_info` (informational periods) and solve one perfect foresight
  problem per informational period, stitching the first period of each into the final path. The solver forces
  `endval_steady`, errors if one problem fails.
* `extended_path`: defaults `ep.periods=200` (here `solver_periods`), `ep.stochastic.order=0`,
  `ep.stochastic.quadrature.nodes=5`, `ep.maxit=500`, `ep.stack_solve_algo=7`, `ep.solve_algo=9`,
  gaussian innovations through `extended_path_shocks.m` (`randn` times the Cholesky factor), results in `oo_.endo_simul`
  and `oo_.extended_path.status`.

## Manual vs code

* Manual: `stack_solve_algo=7` can't use `solve_algo` 5-8; I ran 9, 1, 0, 3 only (all fine).
* Manual and code agree on defaults (`maxit` 50, `tolf` = `tolx` = 1e-5), `stack_solve_algo` 0..10 (the code checks the
  range and the "without block or bytecode" list: the manual says 4 and 5 need `bytecode` and/or `block`, 5 needs
  `bytecode` only; the code rejects both without either).
* Manual (`extended_path`): `solver_periods` default 200; the code names it `ep.periods`; the manual calls the
  simulation length `periods`, the JSON gives `ep.periods` = solver periods and `periods` = simulation length
  (`x02`: `{'ep.periods': 40, 'ep.stochastic.order': 1, 'periods': 8}`).

## Cleaning of the survey models

`resid;`, `rplot`, `check;`, the native `shock_vals_*` assignments (and `g_initial=0.02;` in `Solow_SS_transition`, a variable the model never uses) were removed; shocks that were
built with native MATLAB (`Ramsey_Cass_Koopmans`, `Solow_nonstationary`) were rewritten with preprocessor macros (`@#for`
loops, `periods 1, 2, ..., N; values v1, ..., vN;`; note that `periods 1:30;` with one value gives that value to
every period, and `values` only takes numeric literals) so that Dynare.jl and MATLAB run the same file. `Stock_SIR_2020` has two solver
calls (`tolf=1e-8`, then `lmmcp`); the fixtures keep the state after the last one.

## Dynare.jl today (static reading, Julia not run)

| What | Where | Note |
|---|---|---|
| `perfect_foresight_setup` | `src/DynareParser.jl:297`, `perfectforesight.jl:206-221` | reads only `periods`, `datafile`; `first/last_simulation_period`, `endval_steady`, `endval_steady_nocheck` silently ignored; error only for `periods == 0` |
| `perfect_foresight_solver` options | `perfectforesight.jl:44-84` | only `noprint`, `print`, `homotopy`, `lmmcp.status`, `no_homotopy`; `maxit/tolf/tolx` never match (surprise 1); all others silently ignored (CLAUDE.md section 8 wants an error) |
| homotopy | `perfectforesight.jl:31,65-70` | field stored, never used |
| result status | none | `oo_.deterministic_simulation` is not produced; `DynarePerfectForesightSimulationFailed` (`perfectforesight.jl:7`) is defined and never used anywhere in `src/` (grep) |
| `simul` | `DynareParser.jl:343` | "Unrecognized statement" |
| `mshocks` | `DynareParser.jl:343` | "Unrecognized statement"; `shocks` handled in `initialization.jl:383-402`, deterministic ones by `set_deterministic_shocks!` (`:533`) which fills the steady state and overwrites the periods |
| `shocks(learnt_in=)`, `endval(learnt_in=)` | no parsing code | treated as plain blocks (`learnt_in` never read). Machinery to wire them into: `scenario!(...; infoperiod=)` (`initialization.jl:418-440`), `FlipInformation` (`perfectforesight.jl:86`), `recursive_perfect_foresight!` (`:961-1007`, one problem per information period) |
| `perfect_foresight_with_expectation_errors_*`, `extended_path` | `DynareParser.jl:343` | unrecognized |
| `endval!`, `initval!` | `initialization.jl:320-382` | misspelt field `*_exogenous_determinisitic` on the `ExogenousDeterministic` branch (`:339`, `:371`) would throw as soon as a `varexo_det` is set there |
| terminal condition without `steady` | `perfectforesight.jl:422-465` | `endval_endogenous` returned when `trends.endogenous_steady_state` is empty, and then `perfect_foresight_initialization!` (`:469`) gets a `Matrix{Union{Missing,Float64}}`: the `MethodError` of survey bug 3.3 |
| `steady` before the solver | `perfectforesight.jl:487-491` | `compute_steady_state!` is called inside the initialization only when the algorithm is `steadystate` and the steady state is empty |

## Not verified / not done

* Julia was not run (task rule). All "Dynare.jl today" notes are static.
* `stack_solve_algo` 4, 5 with `block`/`bytecode` models, 9, 10 (PARDISO), and 8 on other machines: not reproducible here.
* `extended_path` options `use_first_order_solution`, `hybrid`, `lmmcp`, `integration=stroud`, `ep.stochastic.quadrature.nodes` other than 5,
  order 2: not covered; only orders 0 and 1 with 5 nodes.
* `perfect_foresight_with_expectation_errors_*` with a datafile or with dates: not covered.
* Statuses/iteration counts are recorded; whether Dynare.jl should reproduce them (needs the same bookkeeping) is a decision for the lead.
