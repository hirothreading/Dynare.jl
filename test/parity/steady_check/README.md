# `steady` and `check`: MATLAB Dynare 7.2 reference fixtures

Targets for the steady-state side of the port (phase 2 step 2 of `PORTING_STATUS.md`).
Nothing here is a Julia test yet: these are the MATLAB results and the written-down
MATLAB behaviour that the Julia fixes and the later `test_steady_check.jl` must meet.

* Reference: MATLAB Dynare **7.2** (`/Applications/Dynare/7.2-arm64`), MATLAB R2026a, Apple M4.
  The Optimization Toolbox **is** installed on that machine (`solve_algo=0` ran); it is
  recorded in the `cases.csv` header. All 48 cases run in 100 s in one MATLAB session.
* Reproduce: `./run_matlab.sh make_fixtures` (copies the folder to a temporary directory,
  runs `make_fixtures.m` in batch mode, writes the CSVs and `variants/*.mod` back here).
* Expected values come only from that script. The one number-carrying variant
  (`variants/p02_*.mod`: `initval` for `c`, `k`, `h`) is built by the script from the
  steady state MATLAB computed in case `b01`.
* Needs `git add -f` (ignored by `test/.gitignore`): `make_fixtures.m`,
  `RBC_baseline_welfare_steadystate.m`. (`*.mod` and `run_matlab.sh` are not ignored.)

## Surprises (read first)

1. **A partial `steady_state_model` never reaches a solver in MATLAB 7.2.** As soon as a
   block exists the preprocessor writes `+<model>/steadystate.m`, `options_.steadystate_flag`
   becomes 2 (`default_option_values.m:91-97`), and `evaluate_steady_state.m` takes the
   `elseif steadystate_flag` branch: it calls the generated file, which overwrites **only
   the variables (and parameters) assigned in the block**; every other variable keeps its
   start value (`initval`, else 0); then it checks the residuals of the static model against
   `solve_tolf` and fails with "The steadystate file did not compute the steady state"
   (info 19) if any exceeds it. No Newton iteration is ever run. Consequences:
   * `example3ss_partial` (block gives `y,a,b`; `c,k,h` start at their `initval` 1,10,1)
     **fails in MATLAB** (case `b03`, residuals up to 2.3).
   * The three DSGE_mod models with partial blocks (`Gali_2015_chapter_2` missing `nu`,
     `Jermann_1998` missing `c_growth`,`i_growth`, `Sims_2012_RBC` missing `z1,z2,z3`)
     **pass only because 0 is the correct steady state of the missing variables** (they
     are growth rates / zero-mean shock processes) and 0 is the default start value.
     With `initval; nu = 0.3; end;` (case `p03`) the same model **fails**.
   * Dynare.jl does the opposite (section "Dynare.jl today"): it ignores a partial block and
     solves everything numerically.
2. **`nocheck` on a partial block succeeds in MATLAB and errors in Dynare.jl.** Case `p01`
   (`steady(nocheck)` on `example3ss_partial`) returns the block values plus the start
   values (`c=1,k=10,h=1`, residual 2.3 -- not a steady state) and `check` then computes
   eigenvalues of that non-steady point. Case `p05` keeps `nu=0.3`.
3. **`nocheck` does not skip solving in MATLAB.** It only skips the residual check of a
   block/file steady state (`steady.m` passes `~options_.steadystate.nocheck` as
   `steadystate_check_flag` to `evaluate_steady_state.m`, which hands it to `evaluate_steady_state_file.m`). On a model without block, `steady(nocheck)`
   solves numerically as usual (case `n09`: same result as `n00`). Dynare.jl skips the solve
   (`SteadyState.jl:226`).
4. **`solve_algo` 6, 7, 8 and 10 converge to the trivial zero steady state** of `example3ss`
   (`y=c=k=h=0`, residuals 5e-9) from the `initval` start `1,1,10,1,1`; 0,1,2,3,4,9,12,13,14
   find the economically meaningful one (`k=11.08`). Both are solutions of the static model.
   So the Julia test must not require all algorithms to agree (see option table).
5. **Parameters are changed by `steady`** whenever the block (or the external file) assigns
   a parameter: `Jermann_1998` (`a`, `b`, `const`, `i_k` were `NaN` before), `Sims_2012_RBC`
   (`theta`: 0 -> 7.829), `Gali_2015_chapter_6_5` (`lambda_p`, `lambda_w`; the block assigns
   *only* parameters, all 28 variables stay 0 and the residual check passes),
   `RBC_baseline_welfare` (external file: `betta`, `delta`, `gammax`). `params.csv` has
   `before_steady` (run of the same model without `steady`) and `after_steady`.
6. **Default tolerances are loose**: `solve_tolf = eps^(1/3) = 6.06e-6` (the model residual
   after `steady` can be 9e-9, the steady state differs by 1.5e-7 from the `tolf=1e-12` one:
   `n00` vs `b02`), `solve_tolx = eps^(2/3) = 3.67e-11`, `steady.maxit = 50`, `solve_algo = 4`.
   `steady` writes these into `options_` for everything that follows in the run.
7. **`solve_algo=5` is unusable without `bytecode`** (manual lists it; code raises
   "DYNARE_SOLVE: option solve_algo must be one of [0:4,6:14]", case `a05`), and `13` works but
   is not in the manual list.
8. `homotopy_mode` with a `steady_state_model` block **errors** ("Can't use homotopy when
   providing a steady state external file", `steady.m:48`): the flag test is `steadystate_flag`,
   which is non-zero for a block as well (case `h05`).

## Files

| file | content |
|---|---|
| `*.mod` | cleaned models (no inline MATLAB; each ends with `steady...;` then `check;`) |
| `RBC_baseline_welfare_steadystate.m` | the external steady-state file of `RBC_baseline_welfare` (MATLAB file; unchanged from DSGE_mod apart from non-ASCII characters) |
| `variants/*.mod` | the 39 variants the script generates (same text as MATLAB ran; named by case id) |
| `cases.csv` | one row per case: model, the `steady(...)` call, status (`ok`/`error`), MATLAB message, `solve_algo`, `solve_tolf`, `solve_tolx`, `steady.maxit`, `steadystate_flag`, seconds (includes preprocessing, not a benchmark) |
| `steady_state.csv` | `oo_.steady_state` by variable (auxiliary variables included, names as MATLAB), `start_value` (base cases: the vector `steady` started from, from a run of the same model without `steady`), `steady_ok` (0 = value left in `oo_` after a failed `steady`) |
| `residuals.csv` | static-model residuals at `oo_.steady_state` (`evaluate_static_model`), with equation `name` tags when the model has them |
| `params.csv` | `M_.params` before/after `steady` (base cases; variants of groups `partial` and `homotopy` have only `after`) |
| `check.csv` | `M_.nsfwrd` (forward-looking variables), number of eigenvalues > 1 (`dr.edim`), `dr.full_rank`, `check` result (order **and** rank condition), `check` and `resol` info codes, `qz_criterium` |
| `eigenvalues.csv` | `check` eigenvalues (`oo_.dr.eigval`) sorted by modulus; **compare as sets** (the QZ order is not part of the contract) |

Cases, by id prefix: `b` base models; `p` partial-block variants; `n` numerical-solver
options on `example3ss`; `a` `solve_algo` 0..15; `h` homotopy.

### Base cases (`b01`-`b08`)

| id | model | what it covers | MATLAB outcome |
|---|---|---|---|
| b01 | `example3ss_analytical` | complete `steady_state_model` (all 6 variables) | ok |
| b02 | `example3ss` | no block; `initval` start; solved numerically, `steady(tolf=1e-12)` | ok |
| b03 | `example3ss_partial` | block gives `y,a,b` only; `initval` for the rest | **error** (info 19) |
| b04 | `Gali_2015_chapter_2` | partial block, `nu` missing, no `initval` | ok (`nu=0`) |
| b05 | `Jermann_1998` | partial block (`c_growth`,`i_growth` missing); block also sets 4 parameters | ok |
| b06 | `Sims_2012_RBC` | partial block (`z1,z2,z3` missing); block sets `theta`; `predetermined_variables k` | ok |
| b07 | `Gali_2015_chapter_6_5` | block assigns only parameters | ok, all variables 0 |
| b08 | `RBC_baseline_welfare` | external `RBC_baseline_welfare_steadystate.m` (uses `fsolve`; sets parameters) | ok |

`check` results: every successful case has `result = 1`: `b01`/`b02` 4 forward-looking
variables, 4 eigenvalues > 1 (7 eigenvalues); `b04` 3/3; `b05` 8/8; `b06` 3/3; `b07` 3/3;
`b08` 4/4 (`check.csv`). `p01`/`p05` (not steady states) also report `result = 1`: MATLAB's
`check` does not test that the point is a steady state.

## What MATLAB does (from the 7.2 sources)

`steady.m` -> `evaluate_steady_state.m` (`ys_init = oo_.steady_state`, i.e. `initval`/`endval`
values or zeros; `exo_ss = [oo_.exo_steady_state; oo_.exo_det_steady_state]`):

1. `options_.steadystate_flag` (set in `default_option_values.m:91-97` at the start of the
   run): 2 if `+<fname>/steadystate.m` exists (generated from `steady_state_model`), 1 if
   `<fname>_steadystate.m` exists on the path, else 0.
2. **flag 1** (old external file): `[ys, params, check] = <fname>_steadystate(ys_init, exo_ss, M_, options_)`
   (`evaluate_steady_state_file.m:44-46`). The file receives the start vector and `M_`;
   returns the full vector and the **full parameter vector** (NaN-padded like `M_.params`).
   **flag 2** (generated): `[ys, params, info] = steadystate(ys_, exo_, params)` with 1-based
   `params(i)`/`ys_(i)` indices (the file `+<fname>/steadystate.m`).
3. The file's `check` output non-zero -> info 19. Parameters: updated only if
   `max(abs(params1-params)) > 1e-12` or the NaN pattern changed; a parameter that was
   non-NaN and becomes NaN -> info 24; complex parameter -> 23.
4. Auxiliary variables are completed with `<fname>.set_auxiliary_variables` (never solved).
5. If the residual check is on (`~nocheck`): `evaluate_static_model(ys, exo_ss, params, ...)`;
   `max(abs(residual)) > options_.solve_tolf` -> info 19; NaN residual -> 22. (A model
   with `[static]`/`[dynamic]` tagged equations additionally checks the **dynamic** residual
   at the static steady state, `evaluate_steady_state.m`, info 25.)
6. **flag 0**: the numerical solver. Non-linear model: `dynare_solve(@static_problem, ys_init,
   steady.maxit, solve_tolf, solve_tolx, ...)`; linear model (`options_.linear`): one Newton step.
   `dynare_solve.m` returns at once (errorcode -11) when the start already satisfies
   `max|f| < tolf` (any `solve_algo` except 10, 11). `solve_randomize_initial_guess`
   (default **true**) draws random starts (`rand*10`, `randn*10`, `-rand*10`) only if the
   start gives non-finite or complex residuals/Jacobian: a model that needs this (for example
   `example3ss` with no `initval`: `c/c(+1)` is 0/0 at the zero vector) is **not
   deterministic**, so no fixture here relies on it.
7. Post-processing: imaginary part below 1e-7 is dropped, above -> info 21; NaN -> 22.
   Any non-zero info: `steady` prints the static residuals (`display_static_residuals`) and
   `print_info`, which raises the error recorded in `cases.csv`.

### `steady` with a partial block, with and without `initval` (what the lead asked)

* Block variable: value from the block (computed with the **current** parameters, in order,
  so later lines can use earlier ones). `initval` for it is irrelevant (`p02`: `y=7`,
  `a=b=0.3` in `initval`, result equals `b01`; `p06`: wrong `initval` on a *complete* block,
  result equals `b01`).
* Variable not in the block: **start value unchanged** = `initval` value, or 0 if there is no
  `initval` for it. Not solved for. Good start values must be the exact solution (`p02`
  gives `c,k,h` from MATLAB's own `b01` solution and passes, residual 2e-16).
* Parameter assigned in the block: changed in `M_.params` (`params.csv`) before the
  residual check, so equations see the new value.
* Missing variable at 0 and 0 is the right value: passes (`b04`, `b05`, `b06`, `p04`).
* The preprocessor prints `WARNING: in the 'steady_state_model' block, variable 'c' is not
  assigned a value` for each missing variable (visible in the run log).

### `check`

`check.m`: sets `options_.order = 1`, `qz_criterium = 1+1e-6` if empty, calls
`resol(1, ...)` at `oo_.steady_state`. `eigenvalues = dr.eigval` (all generalized
eigenvalues; infinite ones are included, `check.csv` column `n_eig` counts them);
`result = (dr.edim == M_.nsfwrd) && dr.full_rank`. Printing sorts by modulus.
Only `[eig, result, info]` are returned; `edim` and `full_rank` are not stored in `oo_` by
`check` (the script re-calls `resol` with the same inputs to record them).

## Option tables

`steady` options, 7.2 manual (`the-model-file`) against code. "Covered" = a fixture case exists.

| option | default (code) | manual | covered | notes |
|---|---|---|---|---|
| `maxit` | 50 (`options_.steady.maxit`) | 50 | `n05`,`n06`,`n07` | `maxit=1` and `3` fail (info 20); 10 is enough |
| `tolf` | `eps^(1/3)` = 6.0554544523933429e-06 (`options_.solve_tolf`) | same | `n00`,`n01`,`n02` | also the tolerance of the residual check of a block/file |
| `tolx` | `eps^(2/3)` = 3.666852862501036e-11 | same | `n03`,`n04` | |
| `solve_algo` | 4 | 4 | `a00`-`a15` | see next table |
| `nocheck` | off | skip check of provided steady state | `n09`,`p01`,`p05` | surprise 2 and 3 |
| `noprint` | off | no printing | `n08` | |
| `non_zero` | off | print only non-zero residuals | `n11` | display only (`display_static_residuals.m:117-123`); no effect on values |
| `homotopy_mode` | 0 | 0..3 | `h00`-`h03`; `h04` (=4: error "invalid value"); `h05` (block: error) | needs a `homotopy_setup` block, else error (`steady.m:44`) |
| `homotopy_steps` | 10 | 10 | `h01`,`h02`,`h03` | mode 3: maximum number of attempts, not number of steps |
| `homotopy_force_continue` | 0 | 0 | not covered | documented only: `steady.m:60-85`; after a failed step keeps the last successful values and continues |
| `markowitz` | 0.5 | 0.5 | `n10` (accepted, no effect) | only used by `solve_algo=5` with `bytecode` -> documented only |
| `fsolve_options` | none | NAME,VALUE list for `fsolve` | not covered | documented only; used only by `solve_algo=0` (`eval` of the string in `dynare_solve.m`) |

`solve_algo` (`dynare_solve.m`, `evaluate_steady_state.m`), model `example3ss` from its `initval`:

| value | solver | MATLAB result | needs |
|---|---|---|---|
| 0 | `fsolve` | ok, nontrivial root (`a00`; differs from `tolf=1e-12` result by 1.7e-8) | **Optimization Toolbox** (error "You can't use solve_algo=0 ..." without) |
| 1 | `solve1` Newton + line search | ok, nontrivial (`a01`) | |
| 2 | Dulmage-Mendelsohn blocks + `solve1` | ok, nontrivial (`a02`) | |
| 3 | `csolve` (Sims) | ok, nontrivial, **least accurate** (`a03`: 6e-5, residual 2.4e-6) | |
| 4 | blocks + trust region (default) | ok, nontrivial (`a04`) | |
| 5 | sparse Gaussian elimination | **error** (`a05`) without `bytecode` | `bytecode` |
| 6, 7, 8 | Newton with sparse LU / GMRES / BiCGStab (`newton_solve`) | ok, **trivial zero root** (`a06`-`a08`) | |
| 9 | trust region, whole model | ok, nontrivial (`a09`) | |
| 10 | LMMCP | ok, **trivial zero root** (`a10`) | |
| 11 | PATH | **error** (`a11`: "PATH can't be provided with Dynare") | PATH solver installed by user |
| 12 | `solve1` (same call as 1 for `steady`) | ok, nontrivial (`a12`, identical to `a01`) | |
| 13 | block trust region, Dulmage-Mendelsohn (needs Jacobian) | ok, nontrivial (`a13`) | |
| 14 | block trust region (no DM) | ok, nontrivial (`a14`) | |
| 15 | -- | **error** `STEADY: solve_algo must be between 0 and 14` (`a15`) | |

For Julia, the parity test should use `a04`/`b02`-style cases (any converged nontrivial root, 1e-8
when `tolf=1e-12`; for default `tolf` the MATLAB result itself is only good to about 1e-6).

## Manual versus code

* Manual's `solve_algo` list omits 13 (the code accepts it) and lists 5 as usable although the
  code rejects it without `bytecode` (the manual does say "requires the `bytecode` option").
* Manual says a `steady_state_model` block "helps Dynare find the steady state"; the code makes
  a partial block **replace** the solver (surprise 1). The manual does not mention the
  residual check failure for incomplete blocks.
* Manual `nocheck` text ("don't check the steady-state values ... provided ... by a steady-state
  file or a `steady_state_model` block") is accurate; it does not skip solving.
* Manual for homotopy does not say that blocks/files are incompatible with it.

## Dynare.jl today (read from `src/`, nothing was run in Julia)

`steady` is handled in `src/DynareParser.jl:331` (`steady_!`, `src/steady_state/SteadyState.jl:148`);
`check` in `DynareParser.jl:252` calls `check!` which is **a no-op** (`src/perturbations.jl:523`,
body `Nothing`): no eigenvalue computation, no BK/rank result, no printing.

| item | MATLAB 7.2 | Dynare.jl | where |
|---|---|---|---|
| options read | all of the table above | only `noprint`, `steady.maxit`, `solve_tolf`, `solve_tolx`, `homotopy_mode`, `homotopy_steps`, `steadystate.nocheck`; **`solve_algo`, `markowitz`, `homotopy_force_continue`, `fsolve_options`, `non_zero` and any other key are silently ignored** (no `else` branch); the solver is always NonlinearSolve (`solve_algo = "NonlinearSolve"` field is never read from the options) | `SteadyState.jl:48-75` |
| `tolx` default | 3.67e-11 | `SteadyOptions` 0.0; `steadystate!` keyword default `cbrt(eps())`: two different defaults; docstring says `tolf` 1e-8 but code uses `cbrt(eps())` | `SteadyState.jl:52`, `:112`, `:32` |
| `homotopy_steps` default | 10 (homotopy only if mode ~= 0) | 0 (homotopy runs iff steps ~= 0); `homotopy_mode` stored as `v::HomotopyModes` (type assertion on a value that the preprocessor JSON gives as an integer: unverified); only mode 1 exists, other modes `error`; the call `homotopy_steady!(context, homotopy_mode, homotopy_steps, maxit = maxit, nonlinear_solve_algo, tolf = tolf)` passes a 4th positional argument the function does not take (looks like a `MethodError`, unverified) | `SteadyState.jl:54-55,133-136,582-618` |
| partial `steady_state_model` | block variables/parameters set, rest keep start value, residual check, no solve | `check_steadystate_model` is true only if the block covers **all** endogenous variables; otherwise the block is **ignored** and everything is solved numerically from `initval`/zeros (also its parameter assignments, so `Jermann_1998` has `NaN` parameters, `Sims_2012_RBC` `theta = 0`) | `SteadyState.jl:162-181`, `:195` |
| `nocheck` | skips only the residual check | with full block: skips the check (ok); **partial block + `nocheck`: `error("Option nocheck is used but variables are missing ...")`** (MATLAB succeeds); **no block + `nocheck`: skips the numerical solve** (MATLAB solves) | `SteadyState.jl:167-175`, `:226` |
| block-only parameters (`Gali_2015_chapter_6_5`) | params updated | block treated as partial (variables missing) -> ignored | same |
| external `<model>_steadystate.m` | called, flag 1 | not supported (MATLAB file); `has_steadystate_file`/`analytical_steadystate_variables` come only from `steady_state_model`; no clear error today -> model is solved numerically | `DynareParser.jl:127` (`check_function_files!`) |
| start values | `initval` else 0 | `trends.endogenous_steady_state` from `initval` else `zeros` (fixed in 1cb1585) | `SteadyState.jl:78-88,187-193` |
| residual check criterion | `max(abs(resid)) > solve_tolf` (`evaluate_steady_state_file.m`) | `norm(residuals) > tolf` (2-norm: stricter than max-norm) and the error text differs ("The steady_state_model block doesn't solve the static model!") | `SteadyState.jl:479-492` |
| failed solve | `error` with info code and residual print | `solve_steady_state!` ... `Nothing -> Float64` `MethodError` for the survey models (`Sims_2012_RBC`, `Solow_growth_rate_changes`) | see `test/models/DSGE_mod_survey/README.md` |
| `check` | eigenvalues, count, order and rank condition | none | `perturbations.jl:523` |

## Not done / unverified

* Octave behaviour (not installed here), `block`/`bytecode` models, `linear` models in `steady`
  (code read only: `evaluate_steady_state.m`, one Newton step), Ramsey models (`ramsey_policy`
  branch of `evaluate_steady_state.m`), `[static]`/`[dynamic]` tagged equations (code read only).
* `homotopy_force_continue`, `fsolve_options`: documented only.
* `solve_algo=5` and `bytecode`: documented only (`a05` errors).
* MATLAB on x86_64 (the Mac Pro) may differ in the last bits; fixtures are from the arm64 Mac mini.
* `a06`-`a08`, `a10` land on the zero root from this start; other starts may not: do not use as
  a Julia target.

## Exogenous steady state cases (added 2026-12-21)

`make_fixtures_exo.m` (`./run_matlab.sh make_fixtures_exo`), MATLAB Dynare 7.2 (`7.2-arm64`), MATLAB
R2026a Update 3, Apple M4. New files only (the fixtures above were not regenerated): `cases_exo.csv`,
`steady_state_exo.csv` (`oo_.steady_state` and `oo_.exo_steady_state` after the run),
`residuals_exo.csv` (static residuals at them), `eigenvalues_exo.csv` (`oo_.dr.eigval`), `dr_exo.csv`
(`oo_.dr.ys`, `ghx`, `ghu`, and at order 2 `ghxx`, `ghxu`, `ghuu`, `ghs2`, with `order_var`), and
`variants/z*.mod`. `make_fixtures_exo.m` needs `git add -f`. Models: `exo_rbc.mod` (RBC with an
exogenous technology level `A` and a `steady_state_model` block that depends on it) and
`exo_rbc_numeric.mod` (the same without the block).

MATLAB (7.2): the `initval` and `endval` blocks set `oo_.exo_steady_state` (the driver writes
`oo_.exo_steady_state(i) = value`); `steady.m:112` and `resol.m:75` call `evaluate_steady_state` with
`[oo_.exo_steady_state; oo_.exo_det_steady_state]`, and `stochastic_solvers.m:100` evaluates the
derivatives there (`exo_ss`); `dynare_resolve.m` (estimation) and the OccBin files pass
`oo_.exo_steady_state` on. Dynare.jl set the exogenous steady state to 0 in `compute_stoch_simul!`
(upstream commit c5fcd27, 2023), so a model whose steady state depends on a non-zero exogenous value
got a wrong or NaN steady state in `stoch_simul`.

| case | model | statements | point |
|---|---|---|---|
| z01 | exo_rbc | `initval A = 1.2; steady; check;` stochastic shocks, `stoch_simul(order=1)` | the reference |
| z02 | exo_rbc_numeric | same, steady state solved numerically | |
| z03 | exo_rbc_numeric | no `steady` command before `stoch_simul` | MATLAB leaves `oo_.steady_state` at the `initval` values (the computed one is `oo_.dr.ys`) |
| z04 | exo_rbc | order 2 | `ghs2`, `ghxx` at `A = 1.2` |
| z05 | exo_rbc | `initval A = 1; steady; endval A = 1.3; steady;` then `stoch_simul` | MATLAB solves at the `endval` values |
| z06 | exo_rbc | two `initval` blocks (1.2 then 1.5) | the last values |
| z07 | exo_rbc_numeric | `resid` at the `initval` point, no `steady` | |
| z08 | exo_rbc | a deterministic `shocks` block on `A` before `stoch_simul` | does not change `oo_.exo_steady_state` (1.2) |
| z09 | exo_rbc | `perfect_foresight_solver` then `stoch_simul` | preprocessor error in 7.2: one file can't mix the two |
| z10 | exo_rbc | `initval A = 1; endval A = 1.3;` no `steady`, `stoch_simul` | solved at the `endval` side; `oo_.steady_state` keeps the block values |
| z11 | exo_rbc | `steady` between `initval` and `endval` only | same; `oo_.steady_state` is the `A = 1` steady state |
| z12 | exo_rbc | `initval; endval; steady;` then `stoch_simul` | |
| z13 | exo_rbc_numeric | same, numerically solved | |
| z14 | exo_rbc | `endval` then `steady`, order 2 | |

Tolerances as above: 1e-9 for `exo_rbc.mod` (block), 1e-6 for the numerically solved model at the
default `tolf` (steady state, eigenvalues and decision rule; residuals below `tolf`); the exogenous
steady state exactly; the residuals of z07 at 1e-12. Where MATLAB's own `oo_.steady_state` differs
from its `oo_.dr.ys` (z03, z10, z11: `stoch_simul` computed a steady state that no `steady` command
stored), `oo_.steady_state` is `@test_broken` (gaps 0.23, 16.7 and 0.51 for z03, z10, z11): Dynare.jl
keeps one steady state and stores the one `stoch_simul` computes; `dr.ys` and the decision rule
match, and the residuals at Dynare.jl's stored steady state are tested to be below `tolf` (MATLAB's
are at its block values).
After `endval`, MATLAB's `stoch_simul` solves at the `endval` side (`oo_.steady_state`,
`oo_.exo_steady_state`); `compute_stoch_simul!` now does the same (it copies the terminal side of the
trends into the initial one: a `.mod` file can't hold both `stoch_simul` and perfect foresight).
