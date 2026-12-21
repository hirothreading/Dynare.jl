# Decision-rule parity sweep over the DSGE_mod collection (MATLAB Dynare 7.2)

Goal: find bugs of the kind the fs2000 order-2 rule had (2026-12-21: a QuasiTriangular 2x2-block solve, see
`../stoch_simul/README.md`) before users do, by comparing the steady state and the decision rule of every model of
`test/models/DSGE_mod/` (68 published models, Dynare 6 syntax; never edited) with MATLAB Dynare 7.2.

## How it works

1. `make_models.py` (Python 3; uses the Dynare 7.2 preprocessor's macro processor, `DYNARE_REF`) derives a
   reduced copy of each model, mechanically and deterministically (rules in the script's docstring): the macro
   processor expands the file; declarations, parameter assignments, the `model` block, `steady_state_model`,
   `initval`, the stochastic `shocks` blocks, `planner_objective`, `ramsey_model` and `ramsey_constraints` are
   kept up to the first computing command; everything else (inline MATLAB, `verbatim`, estimation, `write_latex_*`,
   plotting, loops, later recalibrations) is dropped. It writes `models/<id>/common.inc`,
   `models/<id>/o<K>.mod` (`steady; stoch_simul(order=K, irf=0, periods=0, nograph, nomoments, noprint);`),
   `models/<id>/reduction.txt` (what was dropped, counted, and why a model is not comparable) and `models.csv`.
   Orders: 1, the order of the file's first `stoch_simul` (2 or 3), and 2 and 3 for every model that is not
   `model(linear)`. `<id>` is the path of the file under `DSGE_mod/` with `/` replaced by `__`.
   Every reduced file passes the Dynare 7.2 preprocessor (checked 2026-12-21, 128 files).
2. `run_matlab.sh` runs `make_fixtures.m` for each comparable model (one MATLAB session per model, in a `mktemp -d`
   folder, a time limit per model, failures logged in `fixtures/run_log.csv` and skipped) and writes
   `fixtures/<id>.csv`: per order the status, `options_.order` after the run, the endogenous names, `order_var`,
   `state_var`, `oo_.dr.ys` and every decision-rule field (`ghx ghu ghxx ghxu ghuu ghs2 ghxxx ghxxu ghxuu ghuuu
   ghxss ghuss`). Fields with more than 2000 entries are stored as a deterministic subsample (every s-th entry in
   column-major order, s = ceil(numel/2000)) plus the sum, the sum of absolute values and the largest absolute value
   over all entries; smaller fields are stored whole. The header records Dynare, MATLAB, the machine and the date
   (`../_common/fx.m`). Settings: `DYNARE_REF`, `MATLAB` (defaults: the M4 Mac mini's), `TIME_LIMIT` (s per model,
   default 1800), `ONLY=id1,id2`. On the Mac Pro:
   `DYNARE_REF=/Applications/Dynare/7.2-x86_64 MATLAB=/Applications/MATLAB_R2025b.app/bin/matlab ./run_matlab.sh`.
3. `test_dsge_mod_sweep.jl` runs each `o<K>.mod` in Dynare.jl and compares (tolerance `1e-9·max(1,|MATLAB|)` per
   entry; sums within `1e-9·(numel + sum|MATLAB|)`). Cases that can't pass yet are in `SW_KNOWN` with the reason
   and are `@test_broken`. `SWEEP_ONLY=id1,id2` restricts the run.

## Not comparable (no `.mod` files; `models.csv`)

- an external `<name>_steadystate.m` (MATLAB code; Dynare.jl doesn't run it): Basu_Bundick_2017, both BP2020_CES,
  Chari_et_al_2007, Gali_2010 and Gali_2010_calib_target, Ghironi_Melitz_2005, both Jermann_Quadrini_2012,
  RBC_baseline_welfare;
- `discretionary_policy` (missing in Dynare.jl): Gali_2008 and Gali_2015 chapter 5 discretion;
- no `varexo` (deterministic models): Solow_SS_transition, Woodford_2003_Chapter_7.

## Status of every model

(filled in from the sweep's results)
