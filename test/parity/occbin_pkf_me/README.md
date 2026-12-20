# Parity test: the OccBin PKF with measurement errors

The piecewise Kalman filter with measurement errors (`H`, MATLAB's `M_.H`): `nkm_pkf_me.mod` is
the NKM model of `../occbin_nkm` with calibrated measurement errors on two of its three observed
variables (standard deviations 0.002 on `yg` and 0.001 on `pi`; none on `inom`).

## Task notes

MATLAB files (Dynare 7.2): the PKF of `../occbin_nkm` (`matlab/+occbin/kalman_update_algo_1.m`
and its callers) already adds `H` to the variance of the forecast errors,
`F = Z P Z' + H(di,di)`; Dynare.jl's port did too, but raised an error when the model had
measurement errors. It now takes `H` from `context.work.Sigma_m` (in the order of `varobs`, as
`M_.H`). Estimated measurement errors are covered by the case below. Not covered: correlated
measurement errors, the IVF with measurement errors (still an error).

## Fixtures

`make_fixtures.m` (through `run_matlab.sh`, under a minute): MATLAB's estimation objective
(`dsge_likelihood` with the PKF), its error code and the log likelihood at the prior mean, the
mode-file point and the 200 prior draws of `../occbin_nkm/pkf_branch_scan.csv`.

## Criteria and tolerances (set before the first comparison)

| Check | Tolerance |
|---|---|
| Log likelihood at the prior mean and the mode-file point | abs 1e-6 (as without measurement errors) |
| Prior draws: failure (error 320) at the same draws | equal |
| Prior draws: log likelihood where both succeed | abs 1e-6, except at draws where MATLAB's own result is ill-conditioned without measurement errors (draws 7, 37 and 47 of `../occbin_nkm`, see its README), which are reported |

## Estimated measurement error (added 2026-12-20)

`nkm_pkf_me_est.mod` includes `NKM_common_me_est.inc`, a copy of `../occbin_nkm/NKM_common.inc`
with one line added to its `estimated_params` block: `stderr yg` with an inverse gamma prior
(mean 0.002, standard deviation 0.001). It comes first in MATLAB's parameter vector (measurement
errors before parameters). `PKF_ME_ESTIMATED=1 run_matlab.sh` writes `fixtures_estimated.csv`:
the objective, error code, log prior and log likelihood at the prior mean, at the mode-file
point with the measurement error at 0.0005, 0.002 and 0.004, and at the 200 prior draws with
the measurement error at its prior mean.

Criteria (set before the first comparison): log prior abs 1e-10; log likelihood abs 1e-6 at the
named points and at the regular draws where both succeed (the ill-conditioned draws 7, 37 and 47
are reported); the same failing draws.

## What the first run found

At one of the prior draws, with measurement errors, the PKF's regime iteration cycles: MATLAB
then takes the regime of the cycle with the highest likelihood and projects conditional on it
(`filter.periodic_solution`, true by default; `kalman_update_algo_1.m`). No draw of
`../occbin_nkm` reached that branch, and Dynare.jl raised an error there. It is now ported; the
criteria are unchanged.

## Results

MATLAB Dynare 7.2 with MATLAB R2026a and Dynare.jl on Julia 1.12 (`--check-bounds=yes`), M4 Mac
mini, 2026-12-20. 5 of 5 checks pass (about 12 seconds).

- Prior mean and mode-file point: log likelihoods equal to 10 decimals (1609.7626500969 and
  1628.9706797149).
- Prior draws: both fail at the same 8 draws (error 320); at the other 189 regular draws the log
  likelihoods agree within 7.7e-9, and at the three ill-conditioned draws within 6.3e-9.
- Estimated measurement error: log priors within 1e-10, log likelihoods within 1e-6 at the four
  named points; both fail at the same 9 draws; within 4.7e-8 at the other 188 regular draws
  (1.1e-7 at draw 37). With it, 16 of 16 checks pass.

## Smoother fixtures

The PKF smoother (`occbin.DSGE_smoother`, the `smoother` option of the `estimation` command) of
the two models of this folder, from MATLAB Dynare 7.2 (R2026a, Apple M4), 2026-12-20. Regenerate:

```
./run_matlab.sh make_smoother_fixtures      # about 3 minutes; the *_smoother.mod files, the mode files and the scan are inputs
SCAN_MOD=nkm_pkf_me_smoother SCAN_EXTRA=300 ./run_matlab.sh scan_smoother_branches   # about 22 minutes (one draw takes 14 minutes, see below)
```

The helper scripts are the ones of `../occbin_nkm` (`smoother_lib.m`, `smoother_fixture_set.m`,
`smoother_instrument.m`, `smoother_uninstrument.m`, `scan_smoother_branches.m`), which
`run_matlab.sh` copies from there. All needs MATLAB R2026a with Dynare 7.2.

Models (Dynare.jl can run them unchanged): `nkm_pkf_me_smoother.mod` (calibrated measurement errors,
`include NKM_common.inc` of `../occbin_nkm`, shocks block for `yg` 0.002 and `pi` 0.001) and
`nkm_pkf_me_est_smoother.mod` (estimated measurement error on `yg`, `NKM_common_me_est.inc`), both
with `estimation(... mode_file=<model>_mode, mode_compute=0, nobs=120, smoother,
consider_all_endogenous, filter_step_ahead=[1:4], smoothed_state_uncertainty)`.

Point: the mode-file point of `../occbin_nkm/nkm_mode_file_point.csv` (`nkm_pkf_me`), and the same
with the estimated measurement error 0.002 first in the vector (`nkm_pkf_me_est`; the
`mode_file_point_se_0.002` of `fixtures_estimated.csv`). The mode files `nkm_pkf_me_mode.mat` and
`nkm_pkf_me_est_mode.mat` are written by `make_smoother_fixtures.m` (`xparam1`, `parameter_names`,
`hh`, `fval`). **`hh` is an identity placeholder and `fval` is 0:** they are not a Hessian and an
objective value (`mode_compute=0` and no MCMC do not use them; the Laplace approximation is not in
the fixtures). `parameter_names` are the names MATLAB gives (`SE_epsg`, ..., `SE_EOBS_yg` first for
`_est`).

Files (`field,name,step,period,name2,value` as in `../occbin_nkm`; the header lines say what each is):

| File | Content |
|---|---|
| `fixtures_smoother_pkf_me.csv`, `fixtures_smoother_pkf_me_est.csv` | `SmoothedVariables`, `UpdatedVariables`, `FilteredVariables`, `SmoothedShocks`, `SmoothedMeasurementErrors`, `FilteredVariablesKStepAhead` (steps 1 and 4 only; the command computes 1 to 4), `State_uncertainty` (diagonal only), `Init_State`, and the linear smoother (`linear_SmoothedVariables`, `linear_SmoothedShocks`) |
| `*_regimes.csv` | `run,history,iteration,period,regime,regimestart` for the final, realtime and per-iteration regime histories, and the scalar flags as rows (`history` = flag name, value in the `iteration` column): `error_flag`, `warning_flag`, `loop_counter`, `is_periodic`, `is_last_simulation_converged`, `realtime_successful`, `realtime_converged`, `conditional_ran`, `conditional_converged`, `fallback_ran`, `final_block`, `results_stored` |
| `*_trace.csv` | `stage,quantity,name,period,value` for `realtime`, `conditional`, `iter<k>` with `alphahat`, `alphahat0`, `etahat`, `epsilonhat` (smoothed measurement errors, varobs order), `ahat` (realtime only), from an instrumented copy of `+occbin/DSGE_smoother.m` (as in `../occbin_nkm`) |
| `*_trace_regimes.csv` | regime history going into and out of each stage |
| `*_point.csv` | the parameter vector of the point |
| `smoother_checks.txt` | the flags of every point, the check that the original routines, the instrumented copy and the direct call give bit-identical `oo_` (`isequaln`), and flags at the prior mean and (for `_est`) the other measurement-error values |
| `smoother_branch_scan.csv`, `.txt` | the scan below |

`loop_counter` is the variable `iter` of `DSGE_smoother` at its end: 1 means the `while` loop did
not run; a value *k* means *k*-1 passes of the loop (the loop makes at most 9 passes, `maxiter` 10).

### What MATLAB gives at the mode-file point (contradicting Julia's report for `nkm_pkf_me`)

| Model | `warning_flag` | `loop_counter` | `is_periodic` | conditional smoother | Final binding periods (realtime) |
|---|---|---|---|---|---|
| `nkm_pkf_me` | **320** | **2** | 0 | ran, did not converge | 29 (28) |
| `nkm_pkf_me_est` | 320 | 2 | 0 | ran, did not converge | 28 (28) |

Julia reported warning 321 after 3 iterations for `nkm_pkf_me`: **MATLAB does not do that at the
mode-file point.** It gives 320 after 2 (loop counter 2) for both models, so the `_est` report
(warning 320 after 2 iterations) agrees and the `nkm_pkf_me` one does not. A periodic result with
loop counter 3 occurs in MATLAB at the **prior mean** of `nkm_pkf_me` (direct call, `smoother_checks.txt`)
and at draw 4 of the scan; check the Julia run is at the prior mean or at a point that was not the
mode-file point. For `nkm_pkf_me_est` MATLAB gives warning 0 (no loop) at the measurement error
0.0005, 320 at 0.004 and at the prior mean.

### Scan of prior draws on the ME model

`smoother_branch_scan.csv/.txt`: the 200 draws of `../occbin_nkm/pkf_branch_scan.csv`, 300 more from
the same seeded generator (`rng(20261219,'twister')`), the mode-file point and the prior mean, with
`nkm_pkf_me_smoother.mod`. Paths of 502 points (a point has exactly one):

| Path | Points | First draws |
|---|---|---|
| `realtime_converged_no_loop` (no loop, warning 0) | 19 | 36 44 60 83 87 98 122 138 |
| `warning_320_other_regime_cond_ran` | 382 | 1 2 3 7 9 11 12 14 |
| `warning_320_other_regime_realtime_failed_cond_ran` | 1 | 245 |
| `warning_321_periodic_cond_ran` | 80 | 4 5 6 8 10 26 28 49 |
| `warning_322_realtime_fallback_cond_ran` | 1 | 137 |
| `error_flag_322_realtime_failed` | 19 | 13 24 46 51 79 127 165 187 |

Surprises: (a) **no clean converging loop exists on this model**: of the 252+180+24+7 draws that
enter the loop, none ends with warning 0 (`conditional_converged` is true at no point; the loop
converges, when it does, to a regime different from the realtime one: warning 320); so no fixture
for "loop_counter > 1 and warning 0" (the script reports that none exists). The only warning-0
points are the 19 without a loop (`loop_counter` 1) and, trivially, the 19 errors. (b) One draw
(462) takes 869 seconds in the smoother (the next ones: draw 470 80 s, 268 21 s, 255 20 s); the median
is 0.32 s. It is in the scan, not in any fixture. (c) At draw 13 (error 322) the PKF likelihood is infinite, so the estimation command stops before
the smoother ("Piecewise linear Kalman filter: There was a problem in obtaining the likelihood.");
its fixture comes from the direct call (I did not check that this holds for all 19 error draws).

Fixtures for scan points (`make_smoother_fixtures.m` takes the first draw of each kind from the
scan; the model is `nkm_pkf_me_smoother.mod` with a mode file at the draw, written by the script and
not kept; the point is in `*_point.csv`):

| Prefix | Draw | `warning_flag` | `loop_counter` | `is_periodic` | Remarks |
|---|---|---|---|---|---|
| `fixtures_smoother_pkf_me_periodic` | 4 | 321 | 3 | 1 | 4 rows of `regime_history_iter` |
| `fixtures_smoother_pkf_me_iter5_320` | 135 | 320 | 5 | 0 | longest loop (5 passes), converged to another regime |
| `fixtures_smoother_pkf_me_fallback` | 137 | 322 | 1 | 0 | realtime fallback: results stored from the realtime pass |
| `fixtures_smoother_pkf_me_error322` | 13 | 0 | 1 | 0 | error flag 322, nothing stored: only the regimes and the trace (`results_stored` 0) |

Draw 78 (periodic, 5 passes) was dropped to save space: it takes the same path as draw 4
(periodic, conditional smoother ran and did not converge, realtime successful), only with 5 passes instead of 3, and draw 135 covers 5 passes.

**Scan-point sets are reduced** (size): the main CSV has `SmoothedVariables`, `UpdatedVariables`,
`SmoothedShocks`, `SmoothedMeasurementErrors` and the `State_uncertainty` diagonal only (no `FilteredVariables`, `FilteredVariablesKStepAhead`,
`Init_State`, linear smoother), and the trace has only `alphahat0`, `etahat` and `epsilonhat` per stage; the regime files are complete. The
mode-point sets (`fixtures_smoother_pkf_me*.csv` without a scan suffix) are complete and unchanged. The retained rows of the reduced files
are identical to the earlier complete files (checked: no new row, the regimes, trace regimes and point files byte-identical).
New files of this folder: 5.6 MB (12.0 MB before).

In all (except 13) the estimation command, the instrumented copy and the direct call are
bit-identical (`smoother_checks.txt`). In the mode-point sets the K-step steps are 1 and 4 and `State_uncertainty`
is the diagonal only, to keep each file near 1 MB.
