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

## Phase 4 cases (added 2026-12-21): stochastic extended path, extended_path options, expectation-errors options

Written by `make_fixtures_p4.m` (`./run_matlab.sh make_fixtures_p4`), MATLAB Dynare **7.2**
(`/Applications/Dynare/7.2-arm64`), MATLAB R2026a Update 3, Apple M4 (header line of every file).
The fixtures above (`cases.csv`, `paths.csv`, ...) were **not** regenerated: the new cases go to new
files, `cases_p4.csv`, `paths_p4.csv`, `exo_p4.csv` (the shocks MATLAB drew, replayed by Dynare.jl),
`pfwee_terminal_info_p4.csv`, `pfwee_shocks_info_p4.csv` (informational periods 1 to 8), and their
`.mod` files to `variants/` (plus `variants/pfwee_e05.csv`, the datafile of `e05`, written by the script).
`ep_options_p4.json` holds the `extended_path` options of every `x` case as the **7.2** preprocessor
writes them (written by `make_ep_options_p4.sh`, which runs `dynare-preprocessor <case>.mod json=parse
onlyjson` on copies of `variants/x*.mod` in a temporary folder): the test
uses them because the pinned 7.0 preprocessor rejects some options (below). 39 cases, about 3 minutes
of MATLAB. As before, MATLAB exits with status 137 after `make_fixtures_p4 finished: 39 cases`.
`make_fixtures_p4.m` needs `git add -f` (`test/.gitignore` ignores `*.m`).

New base models: `ep_rbc.mod` (`pf_rbc.mod` with `A` a parameter: in `pf_rbc.mod` MATLAB's extended
path sets every exogenous variable of the first period to its shock, so `A = 0` in every simulated
period and `y = h = 0`, a degenerate solution at a singular point; that is why `x01`-`x03` are only
solver-accurate), `ep_lmmcp.mod` (`pf_lmmcp.mod` with a stochastic shock).

### Cases

| id | model | statement / point |
|---|---|---|
| x04 | ep_rbc | order 0, 10 periods, `solver_periods=40`; **MATLAB fails in period 8** (first solve and `extended_path_homotopy`) |
| x05 | ep_rbc | order 1 (5 nodes per shock: 25 nodes) |
| x06 | ep_rbc | order 1, `number_of_quadrature_nodes=3` |
| x07, x08 | ep_rbc | order 1, `integration=unscented`, `integration=stroud` (Stroud-Cubature-5) |
| x09 | ep_rbc | order 1, `tree=sparse` |
| x10, x11 | ep_rbc | order 2, 3 nodes, full tree (MATLAB fails in period 11) / `tree=sparse` |
| x12 | ep_rbc | order 1, `hybrid` (= 2) |
| x13, x14 | ep_rbc | `use_first_order_solution` at order 1 / 0 |
| x15 | ep_rbc | order 1 with `histval` |
| x16 | ep_rbc | order 1, 3 nodes, `corr e, u = 0.5` |
| x17 | ep_rbc | order 1, one shock, `integration=stroud` (falls back to Gauss-Hermite with 3 nodes) |
| x18 | ep_rbc | order 3, 3 nodes, `tree=sparse` |
| x19 | ep_rbc | order 3, one shock, 5 nodes (125 paths; MATLAB fails in period 10) |
| x20 | ep_rbc | order 2, 3 nodes, `tree=sparse`, `hybrid` |
| x21 | ep_lmmcp | order 0, `lmmcp` |
| x22, x28 | ep_lmmcp | order 1 with / without `lmmcp`: **MATLAB errors** ("Dimensions of arrays being concatenated are not consistent") on this one-variable model whatever the option |
| x23, x26 | ep_rbc | large shocks (stderr 0.1, 0.05), order 0 / order 1 with 3 nodes: MATLAB fails in period 2 |
| x24 | ep_rbc | order 2, 5 nodes (625 paths), 4 periods, `solver_periods=20` |
| x25 | ep_rbc | `number_of_quadrature_nodes=4`: the 7.2 preprocessor rejects it (odd integer > 1) |
| x27 | pf_rbc | order 1, 3 nodes (the degenerate model) |
| x29 | ep_rbc | order 0, stderr 0.07, 0.04: **period 2 needs `extended_path_homotopy`** (its first loop fails at weight 0.91, the second loop succeeds), period 3 fails (found with an instrumented copy of `extended_path_homotopy.m` in a scratch folder, not part of the fixtures) |
| x30 | ep_rbc | order 1 with `lmmcp`: same paths as x05 to the last digit (MATLAB ignores `lmmcp` at order > 0) |
| e04 | pf_rbc | dates: `shocks(learnt_in=2020Q3)` with date periods, `endval(learnt_in=2021Q1)`, setup with `first_simulation_period`/`last_simulation_period` |
| e05 | pf_rbc | `datafile='pfwee_e05.csv'` (manual's format, 40 informational periods x 3 exogenous) |
| e06, e13 | pf_rbc | `constant_simulation_length` (e01's blocks / e02's `endval`) |
| e07 | pf_rbc | setup with `endval_steady_nocheck` |
| e08 | pf_rbc | `constant_simulation_length` with `last_simulation_period`: error |
| e09 | pf_rbc | e03 with `tolf=1e-10` (tight) |
| e10 | pf_rbc | `histval` |
| e11 | pf_rbc | `mshocks(learnt_in=1)` and `(learnt_in=2)`, `multiply`, `endval` `+=` and `*=`, `mshocks(learnt_in=5)` after the `endval` changes |
| e12 | pf_rbc | dates in `learnt_in` without `first_simulation_period`: error |
| e14 | pf_rbc | `endval(learnt_in=3); A = 2` with `maxit=3` (homotopy inside the informational periods) |
| e15 | pf_rbc | `first_simulation_period` with `periods`, `constant_simulation_length`, `tolf=1e-10` |

### Tolerances

Extended path: `|Julia - MATLAB| <= 1e-9 max(1, |MATLAB|)` on the columns MATLAB computed (Dynare.jl
runs the same trust-region iterations on the same stacked system), the status and the period of a
failure exactly; `x21` (LMMCP, the same solver on both sides since 2026-12-27) too; the solver-limited class of this
file (3e-4 absolute) for `x27` (order 1 on the degenerate pf_rbc model: gap measured 5.7e-7 absolute).
The old `x01`-`x03` (pf_rbc) are now `@test_broken` (gap 0.37 on `k` for x01 and x03; x02 fails in
period 3): on that model MATLAB's steps reach `h < 0`, where `h^(1-alpha)` is complex but multiplied
by `A = 0`, so MATLAB's residuals stay real, while Julia's `^` raises a `DomainError` and the step is
rejected. The first solve then fails in Julia where it succeeds in MATLAB (x01: periods 3 and 4), and
the ported `extended_path_homotopy` keeps the solution of a weight < 1, as MATLAB would. Before the
port of `extended_path_homotopy`, Dynare.jl used the homotopy of `perfect_foresight_solver`, which
finds the full-weight solution, and matched x01 and x03 at 3e-4 by that coincidence; it would not
match x29.
Expectation errors: `oo_.pfwee` exactly (NaN where MATLAB has NaN), paths 3e-4 at the default `tolf`
and 1e-8 for `e09`, `e15` (`tolf=1e-10`).

### What the 7.0 preprocessor (DynarePreprocessor_jll, pinned) does with these options

Checked on 2026-12-21 by running the jll's `dynare-preprocessor` (7.0.0) on one-option files:

| Option | 7.0 jll | JSON key (7.0 = 7.2 where accepted) |
|---|---|---|
| `periods`, `solver_periods`, `order` | accepted | `periods`, `ep.periods`, `ep.stochastic.order` |
| `hybrid` (no value) | accepted | `ep.stochastic.hybrid_order: 2` |
| `hybrid = INTEGER` | **syntax error** | (7.2: `ep.stochastic.hybrid_order`) |
| `lmmcp` | accepted | `lmmcp.status: true` |
| `use_first_order_solution` | accepted | `ep.use_first_order_solution_as_initial_guess: true` |
| `integration = ...` | **syntax error** | (7.2: `ep.stochastic.IntegrationAlgorithm`: `Tensor-Gaussian-Quadrature`, `Stroud-Cubature-5`, `Unscented`) |
| `tree = ...` | **syntax error** | (7.2: `ep.stochastic.algo`: 0 perfect, 1 sparse) |
| `number_of_quadrature_nodes` | **syntax error** | (7.2: `ep.stochastic.quadrature.nodes`; the 7.2 preprocessor rejects even values, x25) |
| pfwee setup `first/last_simulation_period`, `datafile` | accepted | `simul.first_simulation_period`, `simul.last_simulation_period`, `datafile` |
| pfwee setup `endval_steady_nocheck` | **syntax error** | (7.2: `simul.endval_steady_nocheck`) |
| pfwee solver `constant_simulation_length` | accepted | `pfwee.constant_simulation_length` |
| `shocks/mshocks/endval(learnt_in = DATE)` | accepted | `"learnt_in": "dates('2020Q3')"`; `mshocks(learnt_in=k)` is a `shocks` statement with type `multiply_steady_state`; `learnt_in=1` blocks are plain `shocks`/`mshocks` |

The cases whose `.mod` the 7.0 preprocessor rejects (x06-x11, x16-x18, x20, x26, x27: one of
`integration`, `tree`, `number_of_quadrature_nodes`; e07) are `@test_broken` for the command; for the
`x` cases the test then runs the same `.mod` without the `extended_path` line and calls
`Dynare.extended_path_simulation!` with the 7.2 options of `ep_options_p4.json`. Where the 7.0
preprocessor accepts the `.mod`, the test checks that its options equal the 7.2 ones.
`terminal_steady_state_as_guess_value` (an option of older Dynare versions) is a syntax error in the
7.2 preprocessor itself; `mshocks(learnt_in=..., relative_to_initval)` too, although the 7.2 manual
lists `relative_to_initval` among the options of `mshocks(learnt_in=...)`.

### MATLAB code (7.2) and what the fixtures show

* `extended_path_homotopy.m` (order 0, `method = 2`): when its first loop reaches weight 1 it `break`s
  without storing that solution, and the second loop `continue`s at weight 1 likewise: the path kept
  for the period is the solution of the **previous weight** (< 1), with the scaled initial condition
  of the first loop. x29 (period 2 found by the second loop: `k` goes from 11.08 to 21.73) shows the
  consequence; Dynare.jl ports this behaviour. Only the second loop's success is covered by a fixture
  (x29); a success of the first loop (scaled initial condition) is not exercised. The complex-number
  explanation of x01-x03 above was checked on the arithmetic alone: in MATLAB R2026a
  `0*(-1e-10)^0.64` is real (`isreal` = 1), in Julia `(-1e-10)^0.64` throws a `DomainError`.
* Order 0 often fails although the model is well behaved (x04 in period 8, x29 in period 3, x23 in
  period 2): the trust region stops and both homotopy loops fail, even at weight 0 (instrumented run,
  "loop result 0, weight 0"). Dynare.jl reproduces the failing periods.
* `lmmcp` is read only at order 0 (`perfect_foresight_solver_core.m`); at order > 0 MATLAB ignores it
  (x30 = x05).
* Order >= 1 fails on a model with a single endogenous variable (x22, x28: `find` on the transposed
  1×3 `lead_lag_incidence` gives row vectors that `ep_problem_0.m` concatenates vertically; diagnosis
  from the error message and the code, not stepped through).
* `cubature_with_gaussian_weight.m`, degree 5: `A = 2/(n+2)`, `B = (4-d)/(2(n+2)^2)`, `C = 1/(n+2)^2` use
  the degree `n = 5` where Stroud's formula has the dimension `d` (weights renormalised afterwards);
  ported as is.
* `setup_integration_nodes.m`, tensor rule: the nodes of shock `i` are the Gauss-Hermite nodes times the
  sum of column `i` of the upper Cholesky factor (`repmat(nodes0, 1, n)*Omega`), not a rotation of the
  product grid; with correlated shocks (x16) the rule is not that of `N(0, Sigma)`. Ported as is.
* `ep_problem_1.m` (`tree=sparse`): in the trunk's equations of a period `2 <= i <= order`, the term of
  child `k` uses node `k` as the shock of period `i` itself. Ported as is (x11, x18, x20).
* `perfect_foresight_with_expectation_errors_setup.m` with a datafile: informational periods without a
  column keep NaN in `oo_.pfwee` (the manual asks for `k×p+1` columns).

### Results (2026-12-21, `--project=..`, Julia 1.12, Apple M4)

Phase 4 testset: 243 pass, 13 broken (the 12 `x` cases whose `.mod` the 7.0 preprocessor rejects,
tested through the stripped `.mod`, and e07). Largest gaps: extended path 1.8e-14 relative (all the
tight `x` cases, failure periods equal), x27 5.7e-7 absolute, `Sigma_e` 0, `oo_.pfwee` 0, pfwee paths
2.7e-12 (default `tolf`) and 1.8e-11 (`tolf=1e-10`). x21 (lmmcp, order 0):
see "The LMMCP solver" at the end.
Timings printed by the test (Julia's first call, compilation included, against MATLAB's run of the
whole `.mod` including preprocessing; not a benchmark): x10 (order 2, 81 paths) 13.4 s against 24.9 s,
x19 (order 3, 125 paths) 23 s against 44 s, x24 (order 2, 625 paths) 1.9 s against 4.8 s; but x29
(order 0, about 1000 perfect foresight solves in the homotopy) 24.5 s against 12.9 s (order 0 solves
with the dense-Jacobian trust region of `dynare_solve!`).

## initval_file cases (added 2026-12-21: `make_fixtures_ivf.m`)

Reference: MATLAB Dynare 7.2 (`/Applications/Dynare/7.2-arm64`), MATLAB R2026a, Apple M4 (header of every CSV).
Reproduce: `./run_matlab.sh make_fixtures_ivf` (about 15 s of script time; exit status 137 after the
script has finished, as above: check for the line `make_fixtures_ivf finished: 22 cases`). Needs
`git add -f`: `make_fixtures_ivf.m` (`test/.gitignore` ignores `*.m`). It writes `cases_ivf.csv`,
`setup_ivf.csv` (all of `oo_.endo_simul` and `oo_.exo_simul` right after `perfect_foresight_setup`),
`paths_ivf.csv` (`oo_.endo_simul` after the solver), the data files `variants/ivf_data.csv`,
`variants/ivf_data_dates.csv` (first column `2000Q1`...) and `variants/ivf_data_missing.csv` (no column
`h`), built by the script from the steady state of `pf_rbc.mod` (formula in its header), and
`variants/v*.mod`. Every case is `pf_rbc.mod` + `initval; A = 1; end; steady;` + the statements in
`cases_ivf.csv`. The script is a function: as a script, its variable `dates` shadowed the `dates()`
calls of the generated driver (dynare evaluates the driver in the base workspace) and the dated cases
failed with "Index exceeds the number of array elements" (`make_fixtures.m` and `make_fixtures_p4.m`
are scripts too; their cases don't call `dates()` with a variable of that name, not checked further).

Cases (`initval_file` options; the setup has `periods=20` unless said):
`v01` `datafile`; `v02` `first_obs=3`; `v03` `first_obs=3, last_obs=25`, setup without `periods`
(MATLAB's `options_.periods` from the file: 21); `v04` `first_simulation_period=4, last_simulation_period=20`
(17 periods); `v05` `first_obs=2, last_obs=12, nobs=11` (consistent: works, 9 periods); `v06` `last_obs=22`
(`periods=15`); `v07` `first_obs=2, last_simulation_period=18` (16 periods); `v08` dates `first_obs=2000Q3,
last_obs=2005Q4`; `v09` dates `first_simulation_period=2000Q3, last_simulation_period=2004Q4`; `v10`
`filename=` (deprecated, works); `v11` a `shocks` block on top of the file's `e`; `v12` `histval` (`k(0)`; the
other initial values become 0, MATLAB's `M_.endo_histval`); `v13` setup without `periods` (28 periods).
Errors: `v20` `nobs=10` alone, `v21` `first_obs=2, nobs=10`, `v22` `first_obs=2, last_obs=12, nobs=5`: all three
"Assertion failed." (`histvalf_initvalf.m` asserts `strcmp(caller, 'INITVAL')`, but the 7.2 preprocessor calls
it with `'INITVALF'`: `nobs` works only with `first_obs` and a consistent `last_obs`); `v23` `first_obs=40`,
`v24` `last_obs=40`, `v25` `last_simulation_period=30` (too large for a lead of 1), `v26` a missing variable,
`v27` `first_obs=2, first_simulation_period=5` (inconsistent with a lag of 1), `v28` no such file.

What MATLAB does: the preprocessor writes `[oo_.initval_series, options_.periods] = histvalf_initvalf('INITVALF',
M_, options_initvalf)` (`initvalf.m` no longer exists in 7.2); a later `perfect_foresight_setup(periods=...)`
overrides `options_.periods`. `make_y_.m` and `make_ex_.m` take rows `orig_maximum_lag - maximum_lag + 1` to
`orig_maximum_lag + periods + maximum_lead` of the series (the terminal column too), then `histval` replaces
the first columns, then the `shocks` blocks are applied on top. Error messages start with `INITVALF_FILE:`.

Tolerances (`test_perfect_foresight.jl`, last testset): the setup arrays `1e-12 * max(1, |MATLAB|)`; the
number of periods, the status, the Newton iterations and the homotopy iterations exactly; the error at
1e-8 absolute when the iterations agree; the paths 3e-4 (default `tolf`, as the main cases); errors:
Dynare.jl's message contains MATLAB's.

Results (2026-12-21, Julia 1.12, Apple M4, an environment with PATHSolver and the repository's
Manifest): 139 pass. Setup arrays equal to MATLAB's (gap 0), paths within 2.7e-13, error within
7.1e-15 with the same Newton iterations, `options_.periods` and the homotopy iterations equal; all
nine error cases give MATLAB's message.

## `lin_solve.m` and `lmmcp` (2026-12-21, PYDYNARE_TRIAGE items 11 and 6)

* `t_s04` and `t_g01` (`tolf = 1e-10`): MATLAB's `lin_solve.m` returns a zero Newton step when
  `norm(residual) < sqrt(eps)` (1.49e-8). With `tolf = 1e-10` its Newton iterations stall at a residual
  between the two (log of `t_s04`: 4.65e-9 from iteration 3 to 50, and 2.98e-10 in its second
  homotopy step; `t_g01`: 2.86e-10 at the end of the direct solve), the direct solve fails at `maxit`,
  and the homotopy takes over (20 and 3 iterations).
  `sim1!` now does the same (`linear_step`; `lin_solve.m` also sets non-finite entries of the step to
  0 unless `allow_nonfinite_values`), and the homotopy counts match: the two `@test_broken` are tests.
* `l01` (`lmmcp`): `oo_.deterministic_simulation.error` is the largest residual with the residuals of
  the variables at a bound set to 0 (`solve_stacked_problem.m:115`, `dynare_solve.m:306-308`). Dynare.jl
  reported the residual of the binding equation (0.019); it now reports 2.6e-18 (PATH's solution),
  MATLAB 6.6e-9 (LMMCP's): within the 1e-8 class of the error. `status` is PATH's status.

## The LMMCP solver (2026-12-27)

Dynare.jl now solves `lmmcp` problems with a port of MATLAB's own solver (`matlab/lmmcp/lmmcp.m`, in
`src/perfectforesight/lmmcp.jl`), not with PATH: `l01`, `o52` and `x21` no longer need PATHSolver, `o52` (more unknowns than
PATH's free licence allows) is no longer `@test_broken`, and the three are compared at 1e-9 (they were at 3e-4, and
`l01`'s `error` at 1e-8). What the bullet on `l01` above says of PATH's solution and status is history. PATH is still there,
as in MATLAB: `stack_solve_algo=7, solve_algo=11` (`test/parity/ramsey_constraints`, case `zlb_path`). The bounds and their
many cases: `test/parity/ramsey_constraints`.

`g04` stays `@test_broken`, for another reason, which PATH's licence error hid. Its first command,
`perfect_foresight_solver(tolf=1e-8)`, is a Newton solve without bounds. MATLAB's log: residuals 2.6, 8e-7, 7.6e10, 1.5e85, Inf
(iterations 5 to 9), NaN (10 to 20), 0.18, 1.1e-16: it overflows and comes back. Dynare.jl's residuals
are the same up to iteration 10 (measured). There the Jacobian gets NaN entries and at iteration 11 Dynare.jl's sparse LU fails, so the step
is 0 from then on and the solve ends without a solution; MATLAB's `A\b` presumably still returns some finite numbers
(`lin_solve.m` sets the others to 0). The second command (`lmmcp`), which starts from the paths that the first one left (in Dynare.jl too since
2026-12-27), has nothing to do in MATLAB, and fails in Dynare.jl from the point it gets.
