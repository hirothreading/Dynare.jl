# OccBin estimation: NKM model (Track B, steps b and c)

MATLAB Dynare 7.2 fixtures and timing baseline for OccBin estimation, with the piecewise Kalman
filter (PKF) and the inversion filter (IVF). Dynare.jl has no OccBin support yet, so there is no
Julia test here yet: these are the targets for it.

## Source

Dynare 7.2's own OccBin estimation test, `tests/occbin/filter/NKM.mod` at tag `7.2` of
https://git.dynare.org/Dynare/dynare (Dynare Team, GPL-3+). The model implements Atkinson,
Richter and Throckmorton (2019), "The zero lower bound and estimation accuracy", Journal of
Monetary Economics: a New Keynesian model with a zero lower bound on the nominal rate (one
OccBin constraint), 3 observables (`yg`, `inom`, `pi`), 120 observations and 9 estimated
parameters.

| File at tag 7.2 | sha256 |
|---|---|
| `tests/occbin/filter/NKM.mod` | `e616410bbf83157bb28788f6b988cf7f7f2c2a4344cd7e2d02a0b282259bd1f0` |
| `tests/occbin/filter/NKM_common.inc` | `4667345d834bfdcf76b8992887a55950c79891bc27e7a605a5350310ae1f39fe` |
| `tests/occbin/filter/dataobsfile.mat` (Git LFS) | `8931fe701007f384408f93ea5536561dce09396ac554ff5788113ac3689711a6` |
| `tests/occbin/filter/NKM_mh_mode_saved.mat` (Git LFS) | `6eecd4845a3fa836dd52a551992eb0e6474e90c7b28da7718d91d4b5f12e6e8e` |

Download them with `https://git.dynare.org/Dynare/dynare/-/raw/7.2/tests/occbin/filter/<file>`.
The test on `master` at the end of 2025 was a different version (NaNs at the ZLB, rescaled
shocks, `filter_use_relaxation`, `heteroskedastic_filter`) with a different `dataobsfile.mat`;
don't use it.

## Files

| File | What it is |
|---|---|
| `NKM_common.inc` | The 7.2 file, byte for byte: model, `occbin_constraints`, steady state, `shocks`, `varobs`, `estimated_params`. |
| `nkm_pkf.mod`, `nkm_ivf.mod` | `@#include "NKM_common.inc"`, `occbin_setup` with one filter, and `estimation(datafile='nkm_data.csv', nobs=120, first_obs=1, mode_compute=0, mh_replic=0, plot_priors=0)`. |
| `nkm_data.csv` | `yg`, `inom`, `pi` from `dataobsfile.mat` (`%.17g`, read back exactly). The file's `inom0` (the same series floored at the ZLB) isn't used by the 7.2 test. |
| `nkm_mode_file_point.csv` | The parameter vector in `NKM_mh_mode_saved.mat`. |
| `make_inputs.m` | Writes the two CSV files from the `.mat` files, and checks the clean models (below). Output: `make_inputs_check.txt`. |
| `make_fixtures.m` | Writes `fixtures.csv`. |
| `check_zlb.m` | Checks that the ZLB binds in these evaluations. Output: `check_zlb.txt`. |
| `scan_pkf_branches.m` | 200 draws from the prior (fixed seed): objective, which OccBin filter branches ran, and MATLAB's own sensitivity at each draw: `pkf_branch_scan.csv` (see below). |
| `nkm_pkf_mode.mod`, `make_mode_fixtures.m`, `evaluate_points.m` | Estimation with the PKF: MATLAB's mode search end point (`fixtures_mode.csv`) and its objective at given points (`points_to_evaluate.csv` → `fixtures_points.csv`). |
| `test_occbin_estimation.jl` | The Julia parity test of estimation with the PKF. |
| `test_occbin_pkf.jl` | The Julia parity test of the PKF likelihood. |
| `make_pkf_trace.m` | Per-period trace and branch coverage of MATLAB's PKF likelihood: `pkf_trace.csv`, `pkf_coverage.txt` (see below). |
| `nkm_pkf_smoother.mod`, `nkm_ivf_smoother.mod` | The smoother models: `@#include "NKM_common.inc"`, `occbin_setup` (PKF; IVF with `smoother_inversion_filter`) and the `estimation` command of the 7.2 `NKM.mod` with `mode_file=NKM_mh_mode_saved`, `mode_compute=0`, `smoother`, `consider_all_endogenous`, `filter_step_ahead=[1:8]`, `smoothed_state_uncertainty`, CSV data and `mh_replic=0`. They need `NKM_mh_mode_saved.mat` next to the `.mod` (`run_matlab.sh` copies it from `full_7.2/`). |
| `make_smoother_fixtures.m` | Runs both smoother models and writes the smoother fixtures (see "Smoother fixtures"): `fixtures_smoother_pkf.csv`, `fixtures_smoother_ivf.csv`, `fixtures_smoother_regimes.csv`, `fixtures_smoother_pkf_trace.csv`, `smoother_checks.txt`. |
| `smoother_instrument.m`, `smoother_uninstrument.m` | Put an instrumented copy of Dynare's `+occbin` (only `DSGE_smoother.m` changed, by inserted recording statements) into the temporary folder, and remove it. Used by the two smoother branch scripts. |
| `scan_smoother_branches.m` | Calls the OccBin smoother at 1202 points and records which branch of `DSGE_smoother.m` ran: `smoother_branch_scan.csv`, `smoother_branch_scan.txt`. |
| `make_smoother_branch_fixtures.m` | Fixtures at five of those points: `fixtures_smoother_branches.csv`, `fixtures_smoother_branches_regimes.csv`, `fixtures_smoother_branches_trace.csv`, `fixtures_smoother_branches_trace_regimes.csv`, `fixtures_smoother_branches_points.csv`, `smoother_branch_checks.txt`. |
| `time_matlab.m` | Writes the timing baseline to `benchmark/occbin_nkm/` (results in `benchmark/RESULTS.md`). |
| `run_matlab.sh` | Runs one of the scripts on copies in a temporary folder. |

What the clean models leave out of the 7.2 `NKM.mod`: `options_.TeX=1`,
`options_.occbin.smoother.debug=1`, the `mode_file`, the estimation options `smoother`,
`smoother_redux`, `consider_all_endogenous`, `filter_step_ahead=[1:8]` and
`smoothed_state_uncertainty`, the MCMC runs (`mh_replic=50`), and the forecasts, IRFs, plots,
regime output and LaTeX output. `smoother_inversion_filter` is dropped from the IVF setup (it only
affects the smoother).

## The clean models compute the same likelihood (make_inputs_check.txt)

For each filter, `make_inputs.m` runs the original 7.2 estimation command (`.mat` data, mode file,
smoother options), the same command without the smoother options, and the clean model with CSV
data. All three give bit-identical log likelihoods at the mode-file point (PKF
1648.2707324915839, IVF 1645.2842269484954), and the first two the same Laplace approximation,
1633.7183345211 (PKF) and 1630.7318289780 (IVF), which are also the values the full 7.2 test
prints. The data the clean models load is identical to the `.mat` data.

The mode-file point is not known to be the posterior mode: the file dates from 2021, before the
data and filter setup of the 7.2 test, and its stored `fval` (1589.5) is not the current minus
log posterior there (PKF: 1663.9). The Laplace values use the file's Hessian and are only a
consistency check.

## The ZLB binds (check_zlb.txt)

- IVF: the constraint binds in 28 of the 120 periods (41 to 68) of `occbin.IVF_posterior`'s
  regime history, at both points.
- PKF: `options_.occbin.likelihood.status` is on, and the log likelihood with OccBin is 377.2
  (prior mean) and 277.8 (mode-file point) higher than the plain linear Kalman filter's.

## Fixtures (fixtures.csv)

At the prior mean and at the mode-file point: each parameter, its log prior (`priordens`), the
total log prior, and the log likelihood with each filter (`evaluate_likelihood`,
matlab/estimation/evaluate_likelihood.m, which calls `dsge_likelihood` for the PKF and
`occbin.IVF_posterior` for the IVF). Also the prior means. MATLAB's steady-state Kalman
shortcut (`riccati_tol`), which moved fs2000's log likelihood by 1e-6, can't fire here: with
OccBin, `dsge_likelihood` uses `missing_observations_kalman_filter`, which doesn't use
`riccati_tol`. Planned tolerances for the Julia
test, to be confirmed before it is written: log priors abs 1e-10; log likelihood abs 1e-6 for
both filters, unless reading the MATLAB filters shows a tolerance or iteration limit that makes
a tighter bound meaningless, in which case the reason will be written here first.

## Piecewise Kalman filter likelihood: task notes (Track B, step c)

MATLAB routines (Dynare 7.2): `estimation/dsge_likelihood.m` (OccBin setup, `lik_init = 1`),
`kalman/likelihood/missing_observations_kalman_filter.m` (its OccBin branch),
`+occbin/kalman_update_engine.m`, `+occbin/kalman_update_algo_1.m` (with its local
`occbin_kalman_update0`), `+occbin/dynare_resolve.m`, `+occbin/check_regimes.m`, and the solver
with an initial regime guess (`simul.init_regime` in `+occbin/solve_one_constraint.m`).

`make_pkf_trace.m` records, at the prior mean and the mode-file point (`pkf_trace.csv`):
- the per-period quantities of the filter: the likelihood contribution (halved, as summed into
  the objective), the regime, the updated and predicted states (`a0`, `a1`) and the predicted
  state covariance (`P1`), from a copy of `missing_observations_kalman_filter.m` with one line
  added that stores them (the objective through the copy equals the original bit for bit);
- the restricted state vector (MATLAB's order: the observed variables, then the states);
- the objective of the plain linear Kalman filter at the same points (OccBin off,
  `riccati_tol = -1`), to check data, constant and state layout without OccBin.

Branch coverage (`pkf_coverage.txt`, from MATLAB's profiler, both points): the first update
attempt never fails; the second attempt, from the previous period's regimes, runs in 28 and 29
periods and always finds the same regime; the update step's guess-and-verify loop runs (71 and 83
times), calling the solver with an initial regime guess. Never reached: the brute-force regime
guesses, the mixture of several regime solutions, relaxation, the loss-function guess, the
periodic-solution fix and every error return. The Julia port covers the reached branches and the
small ones next to them (second attempt, mixture, error codes); the others raise an error.

Tolerances (set before the first comparison; they replace the planned 1e-6 for the total, which
is unchanged): regimes exact; per-period likelihood contribution abs 1e-8; total log likelihood
and both objectives abs 1e-6; `a0`, `a1` abs 1e-8 (values up to 1); `P1` abs 1e-10 (values up
to 0.05); log priors abs 1e-10. The state ordering is MATLAB's, so no reordering is involved.

## Piecewise Kalman filter likelihood: results (2026-12-19, Apple M4, Julia 1.12.5)

`test_occbin_pkf.jl`: 44 checks pass and 1 is `@test_broken` (run directly and through
`Pkg.test()`, which reaches it since the Pardiso fix was merged).

- At the prior mean and the mode-file point: the log likelihood agrees to 8.6e-12 and 1.8e-12;
  per period, the likelihood contributions to 1.6e-12, the states to 2.6e-13, the predicted
  covariances to 2.0e-14, and the regime in all 120 periods exactly. The linear filter (OccBin
  off) agrees to 5e-11, the log priors to 3e-14.
- Over the 200 prior draws of `pkf_branch_scan.csv` (brute-force regime guesses ported, see
  below): the 14 infinite objectives are infinite in Dynare.jl too, and the finite ones agree
  within abs 1e-6 except at draws 7 (8.9e-5) and 37 (8.6e-6). The 44 draws that need the
  brute-force guesses agree to 8.3e-7 or better (draw 47; MATLAB's own sensitivity there is
  1.2e-6). Those are the two draws where MATLAB's own objective is not determined to 1e-6: it
  moves by 4.4e-5 and 9.8e-6 when one parameter changes by 1e-12 relative, and by 2.4e-5 and
  3.8e-6 when the initial Lyapunov equation is solved by doubling instead of the Schur method.
  At every draw where Julia and MATLAB differ by more than 1e-8, the difference is 0.2 to 3.3
  times MATLAB's own sensitivity. At draws 7 and 37 the forecast-error variances are
  ill-conditioned (condition number about 4e5, against 290 at the mode-file point), the regimes
  agree in every period, and the differences grow about a thousandfold when the ZLB starts to
  bind (period 40). The test checks the draws where MATLAB's sensitivity exceeds 1e-6 (7, 37 and
  47) together in one `@test_broken`, which stays broken while any of them is out of tolerance
  (a per-draw `@test_broken` would fail as an unexpected pass at draw 47). The scan tolerance is the
  total-objective one, set before the fixture-point comparison; it was applied to the draws
  after the two fixture points had been compared.
- The draws are traced period by period (`TRACE_DRAWS=7,37`, points `draw_7`, `draw_37` in
  `pkf_trace.csv`).

Branches that run but that no test distinguishes: the engine's second update attempt (from the
previous period's regimes) never finds a different regime at the fixture points or any of the
200 draws, so dropping it changes nothing; the mixture of several regime solutions never runs.
The solver's initial regime guess is tested separately (`../occbin_solver`, with `maxit = 1`).

Brute-force regime guesses (`kalman_update_engine.m`, one constraint; with the `guess_regime`
path of `kalman_update_algo_1.m` and the matrix path of `check_regimes.m`): ported on branch
`occbin/brute-force`. MATLAB uses them at 44 of the 200 draws (22%). Mutation checks: dropping
the guesses that bind from the current period makes 2 checks fail; skipping the guessed regime's
matrices makes 1 fail. Shifting the end of the guesses that bind later (5 + 4k to 6 + 4k) changes
nothing: those guesses succeed often (171 times over the 44 draws), but they only seed the
solver and the regime iteration, which converge to the same regime; their exact lengths are not
pinned down by any output.

## Estimation with the PKF: task notes (written before comparing the Julia mode search)

`nkm_pkf_mode.mod` is `nkm_pkf.mod` without `mode_compute=0`: MATLAB runs its default optimizer
(`mode_compute=5`, newrat) from the prior mean, and Dynare.jl its default (BFGS on the posterior
kernel, also from the prior mean); both evaluate the posterior with the PKF.

MATLAB's end point is probably not a proper mode: in both of its runs the Laplace approximation is
NaN (the Hessian newrat ends with is not positive definite), the log reports near-singular
matrices, and the implied standard deviations are about 0.15% of each parameter (`varphip`: 0.18,
against a prior standard deviation of 25). The PKF likelihood has kinks where regimes switch, so a
finite-difference Hessian says little there. `make_mode_fixtures.m` therefore checks positive
definiteness; if it fails, the point is labelled `newrat_end` (as for fs2000) and no standard
deviations are written.

Criteria, set before reading the Julia mode search's result:
1. Wiring: the posterior density that Dynare.jl's estimation uses gives, at the prior mean, the
   log posterior MATLAB prints there (1615.0006469; the linear filter would give 1237.78): abs 1e-6.
2. At MATLAB's end point: Dynare.jl's log posterior and log likelihood against MATLAB's, abs
   1e-6, unless MATLAB's own sensitivity there (as in the scan) exceeds that.
3. At Dynare.jl's end point: one MATLAB evaluation of the objective, abs 1e-6 (same proviso).
4. The optimizers: the log posterior Dynare.jl's search reaches is not more than 1e-3 below
   MATLAB's (1693.5465133). The distance between the two end points is reported in prior standard
   deviations, not tested. If the criterion fails, the test is `@test_broken` with the measured
   reason: newrat is not ported, and Dynare.jl uses BFGS. Whether parity of a mode search on a
   piecewise objective should mean the same point or an equally good value is for the user to
   decide.

The MATLAB search took 12 min 9 s (first run; its last 2 minutes overlapped a Julia process) and
17 min 18 s (second run, overlapping it throughout), so neither is a timing baseline.

### Results (2026-12-19, Apple M4, Julia 1.12.5)

`fixtures_mode.csv` (`make_mode_fixtures.m`): MATLAB's end point is `newrat_end`, not a mode (its
inverse Hessian is not positive definite; Laplace NaN); its log posterior is 1693.5465133, and its
own sensitivity there is about 1e-12. `fixtures_points.csv` (`evaluate_points.m`): MATLAB's
objective at the end point of an earlier Dynare.jl search (`points_to_evaluate.csv`, parameters
rounded to 10 significant digits): log posterior 1693.8915400, sensitivity about 5e-12.

`test_occbin_estimation.jl` (runs the `estimation` command of `nkm_pkf_mode.mod`, about 4
minutes): 3 checks pass and 1 is `@test_broken`.
1. At the prior mean, the posterior that estimation uses equals MATLAB's: pass.
2. At MATLAB's end point, log posterior and log likelihood within 1e-6: pass.
3. At the earlier Dynare.jl end point, the same: pass.
4. The mode search: with BFGS (the estimation default until branch `estimation/newrat`),
   `@test_broken`. BFGS on this piecewise objective is path-sensitive. With
   `--check-bounds=yes` (as `Pkg.test()` runs) it stops at 1692.8355, 0.71 below MATLAB's
   newrat end point, after 4 minutes, with a Hessian that is not positive definite. A run
   without that flag stopped at 1693.8915, 0.345 above MATLAB's, after 24 iterations (about 2
   minutes including compilation). The end points differ from MATLAB's by up to 1.45 prior
   standard deviations (`phipi`). The difference in evaluation order between the two
   configurations is enough to change the path.

The non-positive-definite Hessian used to stop `estimation` with an error; it now warns and
continues, as MATLAB does (`posterior_mode!`, `src/estimation/estimation.jl`).

Since `estimation` runs newrat (`mode_compute = 5`, MATLAB's default; `../newrat`), criterion 4
passes: the search reaches a log posterior of 1696.158423, 2.6 above MATLAB's newrat end point,
in about 3.5 minutes. MATLAB confirms the objective there (point `julia_newrat_end` of
`fixtures_points.csv`, checked by criterion 3). The test now has 5 checks, all passing.

## Smoother fixtures

`make_smoother_fixtures.m` (`run_matlab.sh make_smoother_fixtures`, about 25 s of MATLAB time) runs
the estimation command of the 7.2 `NKM.mod` (its first estimation, and its IVF estimation with
`mh_replic = 0`) on `nkm_pkf_smoother.mod` and `nkm_ivf_smoother.mod`, with MATLAB R2026a Update 3
and Dynare 7.2 (`/Applications/Dynare/7.2-arm64`) on an Apple M4. Options: `mode_file`
(`NKM_mh_mode_saved.mat`, the file of the 7.2 test), `mode_compute=0`, `nobs=120`, `first_obs=1`,
`smoother`, `consider_all_endogenous`, `filter_step_ahead=[1:8]`, `smoothed_state_uncertainty`,
`mh_replic=0`, `nograph`. Dynare.jl looks for the mode file next to the `.mod`, so the Julia test
needs a copy of `full_7.2/NKM_mh_mode_saved.mat` in the folder it runs the `.mod` from (or a path).
The data are `nkm_data.csv` (identical to `dataobsfile.mat`, see above). The default OccBin
smoother options are used (`options_.occbin.smoother.debug` is 0; the debug variant is a check below).

Files (all `#` lines at the top are comments; the header names Dynare, MATLAB and the machine):

- `fixtures_smoother_pkf.csv`, `fixtures_smoother_ivf.csv`: columns `field,name,step,period,name2,value`,
  as `../smoother/fixtures_fs2000.csv`, values in levels with `%.17g`. Fields: `SmoothedVariables`,
  `UpdatedVariables`, `FilteredVariables`, `FilteredVariablesKStepAhead` (steps 1 to 8 in `step`,
  periods 1 to 128), `SmoothedShocks`, `State_uncertainty` (diagonal in all periods; off-diagonal
  entries in periods 1, 41 and 120, listed in the header; 41 is the first period where the ZLB
  binds in the smoothed regime), `Init_State` (smoothed initial state, period 0),
  `linear_SmoothedVariables`, `linear_UpdatedVariables`, `linear_SmoothedShocks` (the linear
  smoother of `oo_.occbin.linear_smoother`, PKF run only), and a `scalar` row
  `LaplaceApproximation` (MATLAB's value at the mode-file point; `oo_.posterior.optimization.log_density`
  is empty with `mode_compute=0`, so there is no log posterior row).
- `fixtures_smoother_regimes.csv`: columns `run,history,iteration,period,regime,regimestart`; `run` is
  `pkf` or `ivf`; `history` is `final`, `realtime` or `iter` as in the task; `regime` and
  `regimestart` are space-separated integers. Scalar rows `error_flag`, `warning_flag` and
  `n_iterations` (value in `iteration`, period 0; empty where the field does not exist).
  The binding period t is the one whose element t has `regime(1) = 1` and `regimestart(1) = 1`.
- `fixtures_smoother_pkf_trace.csv`: columns `stage,quantity,name,period,value`, from an instrumented
  copy of `matlab/+occbin/DSGE_smoother.m` (`save` lines inserted by string replacement, each
  anchor found exactly once; the copy is put in the temporary folder as `+occbin`, and the script
  asserts that `which occbin.DSGE_smoother` points there). Stage `realtime` is the first
  `DsgeSmoother` call with `occbin_options` (the call that also returns the regime history);
  stages `iter<k>` are the calls inside the `while` loop. Quantities: `alphahat`, `alphahat0`
  (period 0), `ahat`, `etahat`, plus `P_diag` and `state_uncertainty_diag` (diagonals, realtime only).
  The endogenous quantities are deviations from the steady state in decision-rule order
  (`M_.endo_names(oo_.dr.order_var)`); the script asserts that the instrumented run reproduces
  `SmoothedVariables`, `UpdatedVariables`, `FilteredVariables`, `FilteredVariablesKStepAhead`,
  `SmoothedShocks`, `State_uncertainty` and the regime history bit for bit.
- `smoother_checks.txt`: what the script found (below).

Findings (`smoother_checks.txt`):

- The ZLB binds in periods 41 to 68 (28 periods) in the smoothed regime of both filters; the PKF's
  realtime and final regime histories are equal.
- The PKF smoother does no iteration here: its realtime pass already gives a fixed point of the
  regimes (`regime_history_iter` has two equal rows, the realtime one and the final one), the `while`
  loop and the conditional-smoother branch do not run, `error_flag = 0`, `warning_flag = 0`. The
  whole PKF smoother is therefore the linear smoother, one `DsgeSmoother` pass with the OccBin
  Kalman update, one `occbin.solver` call and `occbin.check_regimes`. The `iter<k>` stages of the
  trace are empty for this reason. Exploratory runs (not committed) showed the same at the prior
  mean and at 8 random 3% perturbations of the mode-file point: the loop never ran. A forced loop
  (`is_changed = true` in a scratch copy) confirmed that the `iter<k>` `save` line works, but no
  fixture exercises the loop.
- `options_.occbin.smoother.debug = 1` (as `NKM.mod`) gives identical results to the default
  (smoothed variables and shocks, updated and filtered variables, state uncertainty, regimes).
- `smoother_redux` agrees with the full run to 1.1e-14 (smoothed, updated, filtered and k-step ahead
  variables) and 1.8e-13 (shocks), well below the 1e-10 of `NKM.mod`. Its `State_uncertainty`
  is not the same: it differs by up to 2.3e-3 in period 1 (zero in some entries) and by 3.5e-10 in
  the last period; `NKM.mod` does not check it.
- IVF run: `oo_.occbin.smoother` holds only `regime_history` (120 elements, no realtime or iteration
  history, no flags). Written fields: `SmoothedVariables`, `SmoothedShocks` only. `UpdatedVariables`
  is all NaN (not written), there is no `FilteredVariables`, `FilteredVariablesKStepAhead`,
  `State_uncertainty`, `Init_State` or linear smoother, although the estimation command asks for
  them (the IVF smoother is `occbin.IVF_posterior`, which returns only the smoothed states and
  shocks).
- PKF against IVF: smoothed variables differ by at most 0.0216, smoothed shocks by at most 2.21
  (the IVF smoother uses a different initial condition; information only).

Note on `dynare(..., 'noclearall')`: it keeps `oo_` from the previous run in the session, so the
script clears the Dynare globals before each run. Without that, the IVF run kept the PKF run's
`oo_.occbin.*` fields.

## Smoother branches

At the mode-file point the smoother never iterates (see "Smoother fixtures"), so the loop and the
fallback branches of `+occbin/DSGE_smoother.m` need other points.
`scan_smoother_branches.m` (`run_matlab.sh scan_smoother_branches`; `SCAN_EXTRA=1000` made the
committed scan, 16 minutes) calls the smoother at the 200 prior draws of `pkf_branch_scan.csv`,
1000 more draws of the same seeded generator (draws 201 to 1200), the mode-file point and the prior
mean. It calls `occbin.DSGE_smoother` and `store_smoother_results` as `dynare_estimation_1.m` does,
from the state after a run of `nkm_pkf_smoother.mod`, with the instrumented copy of
`DSGE_smoother.m`. No call raised an error. Summary (`smoother_branch_scan.txt`):

| Path | Points | First draws |
|---|---|---|
| realtime regimes already a fixed point, no loop (as the mode-file point) | 1096 | 1, 2, 3, ... (also the mode-file point and the prior mean) |
| realtime smoother not converged, conditional smoother converged (no warning) | 39 | 18, 91, 99, 113 |
| realtime not converged, conditional smoother not converged, last simulation not converged: realtime fallback, `warning_flag = 322` | 7 | 241, 245, 318, 557 |
| realtime smoother failed, no stored results, `error_flag = 322` | 59 | 13, 24, 46, 51 |
| realtime smoother failed, conditional smoother not converged, `while` loop of 7 iterations converges to another regime, `warning_flag = 320` | 1 | 63 |
| periodic regimes (`warning_flag = 321`); loop converging without the conditional smoother | 0 | |

In the first 200 draws, the 14 draws with an infinite PKF likelihood are exactly the 13 draws with
`error_flag = 322` and draw 63. The `while` loop ran at one point only (draw 63, `iter` = 7, from the
realtime-failed start). A loop that converges after the conditional smoother fails, and periodic
regimes, were not found in 1202 points. Median time of a smoother call 0.13 s; a few calls took
much longer (draw 462 213 s, 470 109 s, 505 41 s; the load of the machine during the scan was not controlled, so these
times are only an upper bound).

`make_smoother_branch_fixtures.m` picks, by a rule written at the top of the script (the first
point of the scan matching each pattern: `warning_320`, `conditional_converged` twice,
`warning_322`, `error_flag_`), the draws 63, 18, 241, 13 and 91: the loop with 7 iterations and a
realtime failure (63), the conditional smoother converging (18, 91), the realtime fallback (241) and
no stored results (13). For each it writes the points (`fixtures_smoother_branches_points.csv`, the
nine parameters in MATLAB's order, `%.17g`, enough to set the point), the oo_ results as the
estimation command stores them (`fixtures_smoother_branches.csv`: smoothed, updated and filtered
variables, shocks, `FilteredVariablesKStepAhead` for steps 1 and 8 only (to keep the file small), `State_uncertainty` diagonal; at draw 13 only a
`no_results` row), the regime histories and flags (`fixtures_smoother_branches_regimes.csv`, scalar
rows `error_flag`, `warning_flag`, `loop_counter`, ...), and the trace of the stages
(`fixtures_smoother_branches_trace.csv`: `realtime`, `conditional`, `iter<k>`; with the regime
histories in and out of each stage in `fixtures_smoother_branches_trace_regimes.csv`).

The estimation command with a mode file at the point reaches the smoother at draws 18, 241 and 91
only. At draws 63 and 13 the likelihood is infinite ("Piecewise linear Kalman filter: There was a
problem in obtaining the likelihood"), so `estimation` stops before the smoother; those two
points come from the direct call. At 18, 241 and 91 the script asserts that the estimation command
(original routines), the same with the instrumented routines, and the direct call give
bit-identical results (all result fields, regime histories and flags). The direct call is therefore
the same computation as the smoother inside `estimation` where both exist.

Behaviour of `DSGE_smoother.m` seen in these runs:
- When the realtime smoother fails (draws 63, 13), the history that enters iteration 2 is a single
  element (`regime = 0`, `regimestart = 1`; I did not trace which statement produces it); from
  iteration 3 on the histories have 121 elements again.
- At the first entry of the `while` loop `error_flag` is reset to 0 whatever the earlier simulations
  said; the loop only runs if the last simulation converged.
- `error_flag = 322` (no results) at draw 13: the realtime smoother failed, the conditional smoother ran
  without converging, and the last simulation did not converge. All 59 such points have a failed realtime smoother.
- `warning_flag = 320` at draw 63: the smoother converged, but to regimes that differ from the
  realtime ones (the realtime history is the base regime, no binding period; the final one binds in
  30 periods).
- `warning_flag = 322` (draw 241): the loop does not run (`iter` = 1, the last simulation did not
  converge), and the realtime results are returned.
- The script keeps the fixtures to five points and two k-step-ahead steps to limit the size.

## Also observed

- Running the full 7.2 `NKM.mod` (all its estimations, smoothers and 3 × 50 MCMC draws) took
  3 min 3 s of computing time, then MATLAB R2026a crashed with a segmentation violation after
  Dynare's "Total computing time" line, in the plotting/LaTeX tail of the file (exit status 137).
  Not investigated; the clean models exit normally.
- The jll preprocessor (7.0) and the 7.2 one emit identical `occbin_constraints`, `occbin_setup`
  (`{"likelihood.inversion_filter": false}` for the PKF, `true` for the IVF) and `estimation`
  JSON for these models; the only difference is the 7.2-only `skewness` field in `shocks`.
- `NKM_common.inc` line 90, `rkbar = 1/beta;`, comes out as a `native` statement, which
  Dynare.jl evaluates as Julia code.

## Regenerating

```
SOURCE_DIR=/path/to/the/7.2/mat/files test/parity/occbin_nkm/run_matlab.sh make_inputs
test/parity/occbin_nkm/run_matlab.sh make_fixtures
test/parity/occbin_nkm/run_matlab.sh check_zlb
TRACE_DRAWS=7,37 test/parity/occbin_nkm/run_matlab.sh make_pkf_trace
test/parity/occbin_nkm/run_matlab.sh scan_pkf_branches
test/parity/occbin_nkm/run_matlab.sh make_mode_fixtures
test/parity/occbin_nkm/run_matlab.sh evaluate_points
test/parity/occbin_nkm/run_matlab.sh make_smoother_fixtures
SCAN_EXTRA=1000 test/parity/occbin_nkm/run_matlab.sh scan_smoother_branches
test/parity/occbin_nkm/run_matlab.sh make_smoother_branch_fixtures
test/parity/occbin_nkm/run_matlab.sh time_matlab
```

All eleven need MATLAB R2026a and Dynare 7.2 (CLAUDE.md §6). Recorded on 2026-12-19 with MATLAB
Dynare 7.2 (`/Applications/Dynare/7.2-arm64`), MATLAB R2026a Update 3, Apple M4.
