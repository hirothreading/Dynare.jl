# `resid`: MATLAB Dynare 7.2 reference fixtures

Targets for the `resid` command (phase 2 step 2 of `PORTING_STATUS.md`); 20 of the 68 DSGE_mod
models stop at this statement in Dynare.jl (survey: "Unrecognized statement resid").

* Reference: MATLAB Dynare **7.2**, MATLAB R2026a, Apple M4 (machine in the CSV header).
  12 cases, 15 s of MATLAB. Reproduce: `./run_matlab.sh make_fixtures`.
* Needs `git add -f`: `make_fixtures.m`, `RBC_baseline_welfare_steadystate.m`.
* Each case's `.mod` is in `variants/<case>.mod` and ends with the `resid...;` statement (the
  case `r11` runs under the file name `RBC_baseline_welfare.mod` because the external
  steady-state file is found by the model name; `variants/r11_*.mod` is a copy of that text).


**Relation to `test/parity/small_commands/`.** That folder (another agent, committed) also has `resid` cases on
small models (`resid_wrong`, `resid_ok`, `resid_wrong_partial`, `fs_resid`, with the printed text in
`resid_output.txt`, the residual vector `resid_z`, and the fact that `non_zero` stays set for later `resid` calls). This
folder adds what it does not have: the **steady-state-block interaction** (complete vs partial `steady_state_model`,
external `<model>_steadystate.m`, wrong `initval` hidden by a complete block), `endval` precedence, the
auto-generated equation tags, the `solve_tolf/100` zeroing on realistic models (`example3ss*`, `Gali_2015_chapter_2`,
`RBC_baseline_welfare`) and the check that `resid` stores nothing (`state_after_resid.csv`). Use both: `small_commands`
for the basic output, this folder for the steady-state interplay.

## What `resid` does (7.2 sources: `display_static_residuals.m`, the generated driver)

`resid;` / `resid(non_zero);` becomes `display_static_residuals(M_, options_, oo_)` (driver, preceded
by `options_.steady.non_zero = true` for the option). The function:

1. warns if `oo_.steady_state` has imaginary parts;
2. **if `options_.steadystate_flag` is non-zero (a `steady_state_model` block, complete or
   partial, or an external `<model>_steadystate.m`)** it first calls
   `evaluate_steady_state(oo_.steady_state, exo, M_, options_, false)` (no residual check) **on local copies**
   (`oo_` and `M_` are passed by value, so nothing is stored), so the residuals shown are those
   at the block's values completed by the start values (case `r08`: a complete block gives zero
   residuals whatever the `initval` says; `r07`: a partial block gives non-zero ones);
3. residuals `z = evaluate_static_model(oo_.steady_state, [exo; exo_det], M_.params, M_, options_)`
   (all `M_.eq_nbr` equations, auxiliary ones included in `z`);
4. prints **only the original equations** (`1..M_.orig_endo_nbr`; Ramsey: the original ones after the
   multiplier equations; discretionary: the first `discretionary_orig_eq_nbr`), one per line:
   `Equation number %u: <name>: %14.6f`, with the equation number right-aligned to the
   width of `M_.eq_nbr` and the name left-aligned and padded to the longest tag value. A residual with
   `|z| < solve_tolf/100` is printed as exactly 0 (`solve_tolf` = 6.06e-6 by default, so
   below 6.06e-8). Without any tag the format is `Equation number %u: %g`. (In the 7.2 files the
   preprocessor always writes a `name` tag, for an equation without one: the name of the
   left-hand variable when it is a single variable, else the equation number: see
   `r06`/`r07`: `1`, `k`, `y`, `4`, `a`, `b`.)
   Complex `z`: `real: ..., imaginary: ...`.
5. `non_zero`: lines with an exactly-zero (after the threshold) residual are not printed; if all
   are zero it prints `All residuals are zero` (`r04`).
6. Complementarity conditions (`lb/ub` from `static_complementarity_conditions`): with
   `solve_algo` 10 or 11 the equations at a bound are set to 0 and the header says
   `(accounting for complementarity conditions)`; otherwise `(ignoring complementarity conditions)`
   is added when any bound is finite. Not covered by a fixture.

**It stores nothing**: `oo_.steady_state`, `M_.params`, `oo_.dr` are unchanged (file
`state_after_resid.csv`: in `r08` the state is the wrong `initval`, not the block's values).
The returned `z` exists only when called as a function (`nargout > 0`; then nothing is printed).
With an `endval` block present the residuals are those at the **endval** values (case
`r05`: the manual says "values of the last `initval` or `endval` block": consistent).

## Files

| file | content |
|---|---|
| `resid_rbc.mod` | small tagged RBC model, no block; `initval` deliberately wrong |
| `example3ss*.mod`, `Gali_2015_chapter_2.mod`, `RBC_baseline_welfare.mod` (+ `_steadystate.m`) | copies of the `steady_check` models (their final `steady`/`check` lines are removed by the script) |
| `cases.csv` | per case: model, statements at the end of the file, status, `non_zero` option in force, `solve_tolf`, `steadystate_flag`, number of equations |
| `residuals.csv` | per case and equation: `raw` (`display_static_residuals` output for **all** equations, including auxiliary ones), `shown` (what the print-out shows: 0 below `solve_tolf/100`), equation `name` tag |
| `state_after_resid.csv` | `oo_.steady_state` after the run (shows that `resid` changes nothing) |
| `printed/*.txt` | the exact MATLAB print-out of each case (for format checks) |

Cases: `r01` wrong `initval`; `r02` same with `non_zero`; `r03` after `steady` (all printed as
0); `r04` after `steady` with `non_zero` ("All residuals are zero"); `r05` with an `endval`
block; `r06` `example3ss` (no tags beyond the automatic ones); `r07` partial block + `initval`;
`r08` complete block + wrong `initval`; `r09` partial block with named tags (`Gali_2015_chapter_2`,
12 tagged equations, equation numbers right-aligned to width 2); `r10` the same with
`initval nu = 0.3` (two non-zero residuals); `r11` external steady-state file; `r12`
partial block with `non_zero` (eq. 5 and 6 are not printed).

Tolerance for a Julia test: `raw` to 1e-10 absolute for the non-zero entries (these are exact
evaluations of the static model, no iteration); entries printed as 0 must be `< solve_tolf/100`;
compare the printed text only if string output is a goal.

## Option table

| option | default | covered |
|---|---|---|
| `non_zero` | off (`options_.steady.non_zero = false`) | `r02`, `r04`, `r12` |
| (none other in 7.2) | | |

## Manual versus code

* Manual: "using the values given for the endogenous in the last `initval` or `endval` block (or
  the steady-state file ...)". Code: with a `steady_state_model` block or file, the block/file is
  evaluated first, so the `initval` values of the variables it assigns are **not** used (`r08`),
  and for a partial block the other variables keep their `initval` values (`r07`).
* Manual says nothing about the `solve_tolf/100` zeroing threshold, which hides residuals up to
  6e-8 under the default tolerance.

## Dynare.jl today (read from `src/`, nothing run)

* `resid` is **not handled**: `DynareParser.jl:338-343` (the `else` branch of `parse_statements!`)
  raises `Unrecognized statement resid`. The preprocessor JSON is
  `{"statementName": "resid", "options": {"steady.non_zero": true}}` (the options dict is
  empty for plain `resid;`).
* Building blocks that exist: `get_static_residuals!(ws, params, endogenous, exogenous)`
  (`src/model.jl:98`, all equations incl. auxiliary), `StaticWs(context)`,
  `check_steady_state` / `display_residuals` (`SteadyState.jl:479-492`: 2-norm test, prints
  `i  r` for `abs(r) > eps()`, no names, no thresholding at `tolf/100`).
* Equation tags (`[name='...']`) are not kept anywhere I could find (`grep` finds no
  `equations_tags` use): printing names needs the tags from the JSON model block
  (`model` -> `lhs`/`rhs`/`tags`; check `DynareParser.jl` `model!` before relying on it).
* A `steady_state_model` block that is complete is evaluated by `evaluate_steady_state!`
  (`SteadyState.jl:195-198`); the partial-block semantics of MATLAB (surprise 1 of
  `../steady_check/README.md`) must be reproduced for `r07`/`r09`/`r10`.

## Not covered / unverified

`resid` for Ramsey (`ramsey_model`) or discretionary models, `solve_algo` 10/11 header text,
complex residuals, `[static]`/`[dynamic]` tagged equations, Octave.
