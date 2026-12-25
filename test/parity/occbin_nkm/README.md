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
| `make_pkf_noise.m` | The measured noise of MATLAB's objective at those draws (`../measured_noise.jl`): 4 evaluations with every parameter nudged by 1e-13 relative (fixed seed), `pkf_branch_scan_noise.csv` (about 6 minutes). |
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
  bind (period 40). The scan tolerance is the total-objective one, set before the fixture-point
  comparison; it was applied to the draws after the two fixture points had been compared.
- Since 2026-12-22 the draws 7, 37 and 47 (where MATLAB's sensitivity above exceeds 1e-6) are
  listed as ill conditioned and checked one by one with the measured-noise criterion decided by
  the user (`../measured_noise.jl`): `|Julia - MATLAB| <= 10 move + 1e-9 max(1, |MATLAB|)`, with
  `move` the largest change of MATLAB's objective over 4 evaluations with every parameter
  (`M_.params` and the estimated vector) multiplied by `1 + 1e-13 s`, `s = ±1` from a fixed seed
  (`make_pkf_noise.m`, `pkf_branch_scan_noise.csv`; the base evaluation reproduces
  `pkf_branch_scan.csv` bit for bit). Moves 1.0e-4, 2.1e-5, 2.1e-6; bounds 1.0e-3, 2.1e-4,
  2.2e-5; gaps on the M4 (Julia 1.12) 8.9e-5, 8.6e-6, 8.3e-7: all three pass, and
  `test_occbin_pkf.jl` has 54 passing checks and none broken. Until then they were checked
  together in one `@test_broken` against abs 1e-6. The moves are mostly the objective's own
  response to the nudge: at 21 other finite draws 10 move exceeds 1e-6 too (those agree within
  1e-6 and are not listed).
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
in about 3.5 minutes. (Since 2026-12-24, with the inverse gamma hyperparameters solved as MATLAB
does, the start and the log prior differ in their last digits and the search ends at 1695.948571
on the M4, at 1696.003547 and 1695.977289 on the 2013 Mac Pro under Julia 1.13 and 1.10: above
MATLAB's end point on the three, so the mark for Julia 1.10 on x86_64 is gone. With the start at the declared prior mean,
bit for bit MATLAB's, later the same day: 1695.486638 on the M4, as `../newrat` on NKM, 1696.223537 and 1696.052176 on
the Mac Pro under Julia 1.13 and 1.10.) MATLAB confirms the objective there (point `julia_newrat_end` of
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

## smoother_redux (`nkm_pkf_smoother_redux.mod`, `fixtures_smoother_pkf_redux.csv`)

`nkm_pkf_smoother_redux.mod` is `nkm_pkf_smoother.mod` with `smoother_redux` added to the estimation
options (the second estimation of `NKM.mod`; `make_smoother_fixtures.m` checks that this is the only
difference). `fixtures_smoother_pkf_redux.csv` (2.3 MB) has the same fields as
`fixtures_smoother_pkf.csv` (all 8 k-step steps; `State_uncertainty`: diagonal in every period and
the full matrices in periods 1, 41 and 120); the other fixtures are byte-identical to the previous
ones (checked with `md5`; only the timing line of `smoother_checks.txt` changed).

What differs from the full run (`smoother_checks.txt` (iv); MATLAB R2026a, 2026-12-20):

| Field | Max abs difference redux - full |
|---|---|
| `SmoothedVariables`, `UpdatedVariables`, `FilteredVariables`, `FilteredVariablesKStepAhead` | 1.1e-14 |
| `SmoothedShocks` | 1.8e-13 |
| `State_uncertainty`, 10 of 24 variables (the restricted block, below) | 5e-16 in periods 1, 41, 120 |
| `State_uncertainty`, entries involving the other 14 variables | **up to 2.3e-3 (period 1), 1.6e-5 (period 41), 3.5e-10 (period 120); redux has exactly 0 there** |
| final regime history | identical |

**Which variables carry uncertainty under redux.** Exactly the 10 variables `c inom inomnot k pi s w
x y yg`: in `fixtures_smoother_pkf_redux.csv` every entry of `State_uncertainty` involving one of the other 14 variables (diagonals in
all 120 periods, off-diagonals in the periods 1, 41, 120 that the file holds; magnitudes below 1e-15)
`g lam mc mp n pigap q rk u ups wf wg xg yf` is exactly zero. (462 of the 552 off-diagonal entries of
period 1 are exactly zero in redux where the full run is not; the 90 others, among the 10 variables, agree.) The 10
are the restricted state vector of the code: the 3 observed variables (`yg`, `pi`, `inom`) plus the
7 predetermined variables (by the rule below).

**Why (code reading, Dynare 7.2; not tested beyond the numbers above).**

1. `estimation/dynare_estimation_init.m` (lines ~375 to 400) sets `oo_.dr.restrict_var_list =
   union(observed variables, M_.nstatic+1 : M_.nstatic+M_.nspred)` (in decision-rule order): observed
   plus predetermined variables. With `smoother_redux`, `kalman/DsgeSmoother.m` resolves the model on this
   restricted state vector (`occbin.dynare_resolve(..., 'restrict')`, which also returns the
   regime-specific `T0, R0` it passes on) and `missing_DiffuseKalmanSmootherH3_Z.m` runs the
   smoother on it (`mm` states). With `smoother_redux` it also keeps, per period, the smoothed
   `aalphahat` and `eetahat`, and stores `V` with an enlarged state `[state; shocks]` of dimension
   `mm+rr`: `ptmp=[P1 R*Q; (R*Q)' Q]`, `ntmp=[N 0; 0 0]`, `V = ptmp - ptmp*ntmp*ptmp` (lines ~640 to 700;
   the same for the initial state, `V0`).
2. The other variables (static and not observed) are reconstructed in `DsgeSmoother.m` after the
   smoother (lines ~429 to 700, branch `options_.occbin.smoother.status`): for each period `k`, with the
   regime's transition `A=TT(:,:,k), B=RR(:,:,k), C=CC(:,k)`, `Tstar`, `Rstar`, `Cstar` the rows of the
   variables outside the list, `AS = Tstar*pinv(TTx(:,:,k))`, `BS = Rstar - AS*RRx(:,:,k)`,
   `CS = Cstar - AS*CCx(:,k)`; static ones: `aaa(static,k+1) = AS*alphahat(:,k) + BS*etahat(:,k) + CS`;
   those depending on lagged states (`ilagged`): `Tstar*alphahat(:,k-1) + Rstar*etahat(:,k) + Cstar`.
   Updated variables are rebuilt the same way, and the k-step forecasts `aK` by one-period `occbin.solver`
   calls with the regime of the period (`maxit=1`, `init_regime` shifted by `backward_map_regime` and
   `map_regime`). That is why the means agree to 1e-14.
3. **State uncertainty is not reconstructed in that branch**: the block
   `if ~isempty(state_uncertainty)` (line ~600) creates `sstate_uncertainty = zeros(M_.endo_nbr, M_.endo_nbr,
   gend)` and only fills `(restrict_var_list, restrict_var_list, :)` from `state_uncertainty(1:mm,1:mm,:)`; the same for
   `state_uncertainty0`. The non-OccBin branch (lines ~770 to 790) has an extra loop that fills the rows and
   columns of the static variables with `[C D]*V*[C D]'` (what `../smoother` shows for fs2000: redux
   and full agree to 1e-13); the OccBin branch has no such loop. So the entries of the 14 other variables are zero by
   construction, not small.
4. Why period 1 differs most: the differences are exactly the zeroed entries, and the uncertainty
   of the whole state is largest in period 1 (the smoothed state is least pinned down at the start of the
   sample) and decays: 2.3e-3 in period 1 (at `(k, wf)`), 1.6e-5 in 41, 3.5e-10 in 120. It is not that the restricted block
   differs: it agrees to 5e-16 in all three periods.

For the Julia port: `smoother_redux` must reproduce the means and shocks (1e-10 as in `NKM.mod`);
for `State_uncertainty` either reproduce the zeros (parity with MATLAB's redux, which is what the fixture
holds) or document that the full computation is returned; `NKM.mod` does not test it.

## occbin_write_regimes (`make_tools_fixtures.m`)

Models: `nkm_pkf_smoother_write_regimes.mod` (the PKF smoother of `nkm_pkf_smoother.mod`, then
`occbin_write_regimes(smoother)`, `occbin_write_regimes(smoother, filename=nkm_regimes_named)` and
`occbin_write_regimes(smoother, periods=10, filename=nkm_regimes_periods10)`) and
`nkm_solver_write_regimes.mod` (the `occbin_solver` simulation of `../occbin_solver/nkm_solver.mod`,
then `occbin_write_regimes;` (the default is `simul`), `occbin_write_regimes(simul,
filename=nkm_solver_regimes_named)` and `occbin_write_regimes(simul, periods=10,
filename=nkm_solver_regimes_periods10)`). `occbin_write_regimes(simul)` and `(smoother)` are
accepted by 7.2. Results (`tools_checks.txt`, `fixtures_write_regimes_*.csv`):

- **Where and what:** `<M_.dname>/Output/` (relative to the folder the model runs in, here
  `nkm_pkf_smoother_write_regimes/Output/`), by `occbin.write_regimes_to_xls`
  (`matlab/+occbin/write_regimes_to_xls.m`). The default name is `<M_.fname>_occbin_regimes.xls`
  (`options_.occbin.write_regimes.filename = [M_.fname '_occbin_regimes']`); `filename=X` writes `X.xls`
  (`.xls` is always appended; don't pass an extension) in the same folder. **The file is a real
  XLS (binary BIFF, OLE2 header `D0CF11E0`), not CSV**, with one sheet named `Regimes`; `writetable` wrote it
  on this Mac (macOS, no Windows Excel). An existing file is deleted first.
- **Header and rows:** for one constraint the header is `time, regime_sequence,
  starting_period_of_regime`; with two constraints `time, regime_sequence_1, starting_period_of_regime_1,
  regime_sequence_2, starting_period_of_regime_2`. One row per element of the regime history, `time` =
  1, 2, ...; the two sequence columns are text from `int2str` of the regime vector and of
  `regimestart`, so the entries are separated by **two spaces** (`"0  1  0"`, `"1  2  8"`), and a single regime
  is `"0"`/`"1"`. Smoother: the final `oo_.occbin.smoother.regime_history` (121 rows for the PKF; equal
  to the `final` history of `fixtures_smoother_regimes.csv`, checked), simul:
  `oo_.occbin.simul.regime_history` (12 rows for `nkm_solver`).
- Files: `fixtures_write_regimes_pkf_smoother_occbin_regimes.csv` (121 rows),
  `..._pkf_smoother_nkm_regimes_named.csv` (121), `..._pkf_smoother_nkm_regimes_periods10.csv` (1 row),
  `fixtures_write_regimes_solver_occbin_regimes.csv` (12), `..._solver_nkm_solver_regimes_named.csv` (12),
  `..._solver_nkm_solver_regimes_periods10.csv` (1 row): the sheet read back with `readtable`, text in quotes.
- **Surprise: `periods`.** The manual says "Number of periods for which to write the expected regime
  durations. Default: write all available periods". The code uses `options_.occbin.write_regimes.periods` as the *list of
  time points*: `T = periods; for tp = 1:length(T) ... regime_history(tp)`. So `periods=10` writes **one row, `time` = 10,
  holding the regime of the first history element (period 1)**, not 10 rows
  (`fixtures_write_regimes_*_periods10.csv`). The code was followed; a port that writes the first 10 periods differs from
  MATLAB.
- `type`: `options_.occbin.write_regimes.type` is `simul` by default; the smoother needs
  `(smoother)`. The options persist in `options_` between calls (after the last call of the first model:
  `type = smoother`, `periods = 10`, `filename = nkm_regimes_periods10`).

## smoother2histval (`make_tools_fixtures.m`)

Models: `nkm_pkf_smoother_histval.mod` (`smoother2histval(period=42);` as in `NKM.mod`),
`..._histval_last.mod` (`smoother2histval;`), `..._histval_outfile.mod` (`period=42,
outfile=nkm_histval_42`), `..._histval_invars.mod` (`period=42, invars=(yg pi inom), outvars=(yg pi inom)`),
`..._histval_stoch_simul.mod` (the first, then `stoch_simul(order=1, periods=20, drop=0)`) and
`nkm_pf_histval_file.mod` (second file: `histval_file(filename=nkm_histval_42); perfect_foresight_setup(periods=20);
perfect_foresight_solver;`). The scripts insert `verbatim` blocks that save `M_` and `oo_` before and after the command;
`tools_checks.txt` lists the fields that changed.

What it does (`matlab/smoother2histval.m`, read and run):

- Reads `oo_.SmoothedVariables` and `oo_.SmoothedShocks` (after an MCMC the posterior `Mean`). For OccBin
  nothing is special: they are the levels (steady state added) of the OccBin smoother stored in
  `oo_` (the PKF smoother's final regime history), so the values are those of
  `fixtures_smoother_pkf.csv` at the period asked.
- Only `M_.endo_histval` (and `M_.exo_histval`) change: **from `[]` to `endo_nbr x M_.maximum_lag`
  (24 x 1) and `exo_nbr x 1` (3 x 1)**; nothing else in `M_` or `oo_`
  (`tools_checks.txt`). `M_.endo_histval = repmat(oo_.steady_state, 1, maximum_lag)` first (so variables not in `invars` stay at the
  steady state), then the columns `period-maximum_lag+1 : period` of each variable are copied (one column here). The
  smoothed shocks go to `M_.exo_histval` (here all three, because the default `invars` is every variable in
  `SmoothedVariables` and `SmoothedShocks`; the manual says "state endogenous variables and lagged exogenous", the code
  uses all). `period` defaults to the last observation (120) and must be at least `M_.maximum_endo_lag`;
  `loglinear` models are exponentiated (not relevant here). Values: `fixtures_histval.csv` (period 42),
  `fixtures_histval_last.csv` (period 120), `fixtures_histval_invars.csv` (only `yg pi inom`
  changed, the others at the steady state); columns `field,variable,lag_position,value`.
- With `outfile=F` nothing changes in `M_`/`oo_` (`endo_histval` stays `[]`): it saves a `dseries` (annual
  frequency `1Y`, one observation, the variables `invars` in the order of `SmoothedVariables` fields then shocks:
  the 24 endogenous variables in decision-rule order then `epsg epsi epss`) in `F.mat` **in the current folder**
  (`o.save([dir fname])` is called with `dir` empty, so a path with a folder would lose its
  separator: a bug I did not run). The MAT file holds the dseries fields `FREQ__ INIT__ NAMES__ TEX__ OPS__ TAGS__ DATA__`
  (`fixtures_histval_outfile_content.csv`: `variable,row,value`).
- What follows: `occbin.forecast` (`NKM.mod`) starts from `M_.endo_histval(:,1) - steady state`
  (`+occbin/forecast.m` line 71): `fixtures_histval_forecast.csv` has its `piecewise` and `linear` `Mean` (8
  periods) after `smoother2histval(period=42)`, zero shocks. `stoch_simul(periods>0)` starts the simulation from
  `M_.endo_histval` (`stoch_simul.m` line 226; period 1 equals `dr.ys + ghx*(histval-ys) + ghu*exo_simul(1,:)` to
  2e-16, `tools_checks.txt`; it uses the linear decision rule `oo_.dr`, not the OccBin solver). `perfect_foresight` needs a **second file**: the
  7.2 preprocessor refuses perfect-foresight and stochastic commands in the same `.mod`
  ("one cannot mix perfect foresight context with stochastic context in the same file"). In the second file
  `histval_file(filename=nkm_histval_42)` reads the dseries and `perfect_foresight_solver` ran (status 1);
  `fixtures_histval_perfect_foresight.csv` has `oo_.endo_simul` (24 x 22: the initial condition, 20 periods and the
  terminal period). The model of the second file is the base model of `NKM_common.inc` (I did not check how its occbin equations enter a perfect-foresight run).

## Smoother after an MCMC (`make_mcmc_fixtures.m`, `smoother_mcmc_fields.txt`)

Models: `nkm_pkf_smoother_mcmc.mod` (PKF, `NKM.mod`'s third estimation: `mh_replic=50, smoother,
consider_all_endogenous, filter_step_ahead=[1:8], smoothed_state_uncertainty`),
`nkm_pkf_smoother_mcmc_det.mod` (the same **without** `smoothed_state_uncertainty`, see below) and
`nkm_ivf_smoother_mcmc.mod` (`occbin_setup(likelihood_inversion_filter, smoother_inversion_filter)`, `NKM.mod`'s
IVF estimation), all with `set_dynare_seed(20261220);` before the estimation and the mode file
`NKM_mh_mode_saved` (`mode_compute=0`). Each takes 30 to 55 s in MATLAB. The second run of the `_det`
model gave identical stored draws and posterior means (checked in `smoother_mcmc_fields.txt`).
MATLAB's random numbers cannot be reproduced in Julia: the fixtures store the draws, to be fed
to the Julia posterior smoother.

### Code path (read from `estimation/dynare_estimation_1.m`, `prior_posterior_statistics.m`, `prior_posterior_statistics_core.m`; numbers from the runs)

1. `posterior_sampler`: with `mh_replic=50` and the default 2 chains, 50 draws per chain; `mh_drop=0.5` drops half of them:
   **25 draws per chain, 50 in all** (`options_.sub_draws = 50`, from `set_number_of_subdraws.m`;
   `posterior_max_subsample_draws = 1200`).
2. `prior_posterior_statistics('posterior', ...)` is called (`dynare_estimation_1.m` ~line 575) when `smoother`, `filter_step_ahead` or
   `forecast` is set. `B = options_.sub_draws`. If `B` equals the number of retained draws (as here) all of them are used, in the order of
   `GetAllPosteriorDraws`; otherwise `get_posterior_subsample` takes `B` of them at random. Files: `<fname>/metropolis/<fname>_param1.mat`
   (`stock` 50 x 9, `stock_logpo`, `stock_ys`), `_smooth1.mat` (`stock` 24 x 120 x 50), `_inno1.mat`, `_update1.mat`,
   `_filter_step_ahead1.mat`, `_occbin_regime1.mat` and `_occbin_realtime_regime1.mat` (struct arrays 121 x 50 for the PKF,
   120 x 50 for the IVF), `_init_state1.mat`, `_state_uncert1.mat`, ...
3. Per draw, `prior_posterior_statistics_core.m`: set the parameters, `compute_decision_rules`, then with OccBin
   (options copied to `opts_local`: `occbin.smoother.debug = false`, `plot = false`, `store_results = false`,
   `waitbar = false`, **`linear_smoother = false`**, `verbosity = 0`):
   - **PKF:** `occbin.DSGE_smoother(deep, gend, Y, data_index, missing_value, M_, oo_, opts_local, bayestopt_, estim_params_)`. If `error_flag(1)`:
     prints `prior_posterior_statistics: One of the draws failed with the error: <message>`, the draw is **not stored** (`is_successful_draw =
     false`; it does not increment the draw counter). After the draws, `pm3(... 'Params' ...)` returns the number of stored draws `B1`
     and `B = B1` if smaller: the statistics are over the successful draws only. (No draw failed here: 50 of 50, no message.)
   - **PKF with `smoothed_state_uncertainty` (the `NKM.mod` option):** after the smoother, the code takes the smoothed initial state
     `a0T` and its uncertainty `state_uncertainty0`, builds a square root by SVD and draws `alphahat01 = U*sqrt(S)*randn + alphahat1`, then
     **runs `DSGE_smoother` again from that random initial state** (`M_.endo_initial_state`, `lik_init = 2`, `Harvey_scale_factor = 0`), up to 10 tries
     (on failure first with the mean initial state, then, in the first or tenth try, with the original settings, otherwise another random draw).
     So the per-draw smoothed variables, shocks and regimes depend on `randn`: **they are not a function of the parameter draw alone** and cannot be
     replayed from the draws. `nkm_pkf_smoother_mcmc_det.mod` omits the option so that the per-draw smoother is deterministic. (Since
     2026-12-25 the random numbers are recorded too, see "The random initial states, deterministic" below.)
   - **IVF:** `occbin.IVF_posterior(deep, dataset_, [], options_, ...)` gives `alphahat`, `etahat`, `regime_history`; on `info(1)` it prints
     `prior_posterior_statistics: IVF smoother failed for one of the draws: <message>` and drops the draw; no updated variables (`NaN`),
     the final and the "realtime" regime history are the same; no measurement errors. `options_.smoothed_state_uncertainty`, `filter_step_ahead` and `filtered_vars` are
     **empty/false after the IVF estimation** (see `smoother_mcmc_fields.txt`) although the `.mod` asks for them.
4. `pm3` turns the per-draw files into posterior statistics (mean, median, variance, deciles, HPD, density), `dynare_estimation_1.m` then sets
   `M_` to the posterior mean parameters.
5. **The classical smoother is not run after the MCMC** (`dynare_estimation_1.m` ~line 597: "Bayesian smoother requested before: nothing to do"). So
   there is no `oo_.occbin`, no `oo_.occbin.smoother.regime_history` and no plain `oo_.SmoothedVariables.<name>` vector: afterwards
   `oo_.SmoothedVariables.<name>` is replaced by a struct with `Mean`, `Median`, `Var`, `deciles`, `HPDinf`, `HPDsup`, `density`
   (`smoother2histval` uses `.Mean`; NKM.mod's `occbin.plot_regimes(oo_.occbin.smoother.regime_history, ...)` is before the MCMC).

### Fields after the PKF run (`smoother_mcmc_fields.txt`; sizes for 120 periods, 24 variables, 3 shocks, 50 draws)

- `oo_.SmoothedVariables`, `UpdatedVariables`, `FilteredVariables`, `Constant`: `Mean`, `Median`, `Var`, `HPDinf`, `HPDsup` (24 fields x 120 x 1),
  `deciles` (9 x 120), `density` (512 x 2 x 120). `oo_.SmoothedShocks`: the same for `epsg epsi epss`.
- `oo_.FilteredVariablesKStepAhead` (8 x 24 x 128, the posterior **mean** of the k-step ahead variables) and `...Variances`.
- `oo_.Smoother.TrendCoeff`, `Init_State`, `Trend` (24 fields x 7 statistics), `State_uncertainty` (`Mean`, `Median`, `var`, `post_deciles`,
  `HPDinf`, `HPDsup`; 24 x 24 x 120) and `Init_State_uncertainty` (24 x 24), and **`Occbin_Regime`, `Occbin_Realtime_Regime`**
  (`Mean`, `Median`, `Var`, `deciles`, `HPDinf`, `HPDsup` of `duration` and `start`, 120 x 1): the posterior statistics of the regime
  duration and starting period at each period.
- `oo_.posterior_mean.parameters`, `oo_.posterior_mode.parameters` (9 parameters); no forecasts (`forecast = 0`), no `SmoothedMeasurementErrors` (none estimated).
- The IVF run has `SmoothedVariables`, `SmoothedShocks`, `UpdatedVariables` (all `NaN`), `Constant` and `oo_.Smoother.{TrendCoeff, Init_State, Trend, Occbin_Regime, Occbin_Realtime_Regime}`, but
  no `FilteredVariables*` and no `State_uncertainty`.
- MATLAB prints no failed-draw message in any run. The only warnings: "Some of the parameters have no value (chi, inombar) when using steady",
  "Your parallel setup might be inefficient, you are using 10 Workers" and "MCMC convergence diagnostics are not computed because the total number of draws is too small".

### Fixtures

| File | Content |
|---|---|
| `smoother_mcmc_fields.txt` | the fields and sizes above for the three runs, the console message counts, the files of `metropolis/` |
| `fixtures_smoother_mcmc_{pkf,pkf_det,ivf}_draws.csv` | `draw,logpost,<9 parameters>`: the 50 draws used by the posterior smoother (rows of `_param1.mat`, in the order the smoother used them) |
| `fixtures_smoother_mcmc_{pkf,pkf_det,ivf}_mean.csv` (**`pkf` is reduced** to `Mean`, `Median`, `HPDinf`, `HPDsup` of `SmoothedVariables` and `SmoothedShocks`, 0.65 MB, because that run has random initial states and cannot be replayed; `pkf_det` 1.37 MB and `ivf` 0.79 MB are complete) | `field,stat,name,period,value`: posterior `Mean`, `Median`, `HPDinf`, `HPDsup` of the smoothed variables and shocks; `Mean` of the updated and filtered variables, `Smoother.Init_State`, the k-step ahead variables (steps 1 and 8, `name@step<k>`), the diagonal of `Smoother.State_uncertainty`; `Mean` and `Median` of `Occbin_Regime`/`Occbin_Realtime_Regime`; the posterior mean parameters |
| `fixtures_smoother_mcmc_{pkf,pkf_det,ivf}_perdraw.csv` | `quantity,draw,name,period,value`: smoothed variables, shocks and regime history (`regime`, `regimestart`) of draws 1, 25 and 50 as the per-draw smoother stored them |

Replay in Julia: take the 50 draws of `..._pkf_det_draws.csv`, run the OccBin smoother (linear smoother off) at each, and compare the per-draw values of draws 1, 25, 50 and the posterior
means with `..._pkf_det_perdraw.csv` and `..._pkf_det_mean.csv` (the `pkf` run, with its random initial states, needs its random numbers too, next section; its
`Mean` fields are in `..._pkf_mean.csv`). The draws of the two PKF runs coincide (same seed, the option only changes the smoother).

### The random initial states, deterministic

`run_matlab_mcmc_initial.sh` (`make_mcmc_initial_fixtures.m`, about 1 minute) repeats the run of `nkm_pkf_smoother_mcmc.mod` with a run-time copy of
`prior_posterior_statistics_core.m` that records each draw's random numbers (`../occbin_filter_options/README.md`, "After an MCMC: the random initial
state"), checks that it gives the committed `fixtures_smoother_mcmc_pkf_*.csv` bit for bit, and writes
`fixtures_smoother_mcmc_pkf_initial.csv`. `test_occbin_smoother_mcmc.jl` gives these numbers to `posterior_smoother` and compares draws 1, 25 and 50 and the
posterior statistics at the plain tolerance, beside the statistical test. No unit root here, so the `N_1` line of the diffuse periods plays no part and
the reference is stock Dynare 7.2.

## Smoother options of `occbin_setup` (`make_smoother_option_fixtures.m`)

Seven options of `occbin_setup` act on the smoother: `smoother_periods`, `smoother_maxit`, `smoother_check_ahead_periods`,
`smoother_curb_retrench`, `smoother_periodic_solution`, `smoother_debug` and `smoother_inversion_filter`. The script runs
nine variants (`nkm_pkf_smoother_opt_<variant>.mod`: `nkm_pkf_smoother.mod` with the option in
`occbin_setup(likelihood_piecewise_kalman_filter, <option>)`, so that the option goes through the preprocessor and `occbin.setup`;
`default` has no smoother option) at three points: the mode-file point (`nkm_mode_file_point.csv`) and draws 18 and 241 of
`fixtures_smoother_branches_points.csv` (a mode file at the draw is written by the script; the estimation command reaches the smoother
at all three). Each case is run with the original routines and the instrumented copy (`smoother_instrument.m`) and the two are
asserted identical (`compare_oo`).

* `fixtures_smoother_options.csv`: `variant,point,field,name,period,value`. `flag` rows (`error_flag`, `warning_flag`, `loop_counter` =
  variable `iter` of `DSGE_smoother.m` at its end, `is_periodic`, `conditional_ran`, `conditional_converged`, `fallback_ran`,
  `realtime_successful`, `realtime_converged`, `results_stored`, `n_binding_final`, `n_binding_realtime`); `SmoothedVariables` for
  `c inom inomnot pi y yg` and `SmoothedShocks` for all shocks, 120 periods (levels, as the estimation command stores them). The
  inversion-filter smoother (`pkf_ivfsm`) stores only the final regime history, so it has `n_binding_final` as its only flag. When
  the smoother does not succeed (`error_flag = 322`: `maxit3` and `checkahead5` at draw 241) no results are written to `oo_`, and the
  case has flags only.
* `fixtures_smoother_options_regimes.csv`: `variant,point,history,iteration,period,regime,regimestart` for the final (`oo_.occbin.smoother.regime_history`),
  realtime and `regime_history_iter` histories (not for the inversion-filter smoother, which has the final history only; 120 elements instead of 121).
* `smoother_option_checks.txt`: the flags per case and the difference to the `default` variant at the same point.
* Sizes: 1.63 MB and 0.38 MB (2.0 MB in all).

**Check against the port agent's scratch run.** `run_opts.m` (scratch, same options and points, written outside the repo) and this script agree
exactly: the 27,000 values common to both files (SmoothedVariables and SmoothedShocks, c inom inomnot pi y yg and all shocks, 120 periods,
all variants and points) differ by 0 (`max |difference| = 0`, bit identical in the `%.17g` text), the 48 error and warning flags agree,
and all 11,976 regime rows (final, realtime, per iteration) are identical. The scratch loop counter `n_iterations` is `size(regime_history_iter,1)-1`
and equals `loop_counter` in every case.

What each option changed (flags and differences to `default`, max absolute difference over the six variables / over the shocks):

| option | mode-file point | draw 18 | draw 241 |
|---|---|---|---|
| (default) | realtime pass converged, no conditional smoother, 28 binding periods | conditional smoother ran and converged, 21 binding periods (realtime 22) | warning 322: conditional smoother did not converge, fallback to the realtime result, 26 binding |
| `smoother_maxit=1` | no binding period at all (0), results change (0.009 / 6.4) | same: 0 binding (0.009 / 1.1) | same: 0 binding, realtime pass "converged" (2.3 / 136) |
| `smoother_maxit=3` | identical to default | identical to default | `error_flag = 322`, realtime not successful, no results in `oo_` |
| `smoother_check_ahead_periods=5` | warning 322 and fallback (default converged here), results identical (0 / 0) | warning 322 and fallback, 22 binding, small change (1.9e-5 / 0.014) | `error_flag = 322`, no results |
| `smoother_curb_retrench` | identical to default | identical | identical |
| `smoother_periodic_solution` | identical | identical | conditional smoother not run, realtime pass converged, results change (2.4 / 136) |
| `smoother_periods=20` | identical | identical | identical |
| `smoother_debug` | identical (the option writes `Occbin_smoother_debug_regime_history.mat` in the working folder, which the run leaves behind in its temporary folder; not stored here) | identical | identical |
| `smoother_inversion_filter` | IVF smoother: 28 binding, results change (0.007 / 2.2), final history only | 22 binding (0.017 / 2.3) | 26 binding (2.3 / 136) |

Where the table says identical, the SmoothedVariables, SmoothedShocks and final regime history equal the default's bit for bit
(difference 0). `smoother_curb_retrench`, `smoother_periods=20` and `smoother_debug` have no effect at these three points (no loop
pass runs: `loop_counter` is 1 in all 24 cases that report it), so a test of them with this fixture shows only that the option is accepted and does not
change the result; the loop and its periodic detection are covered by the scan-point sets of `occbin_pkf_me/`.
The 136 at draw 241 is the shock difference between the realtime fallback (default) and a different regime solution and comes from MATLAB.

## Also observed

- MATLAB R2026a crashed with a segmentation violation after the script had finished (after `make_tools_fixtures: done`; exit
  status 137 of `run_matlab.sh make_tools_fixtures`), as it did after the full `NKM.mod`; the outputs were complete. It happened at the end of every run of
  `make_tools_fixtures` (5 of 5) and not at the end of `make_mcmc_fixtures` or `make_smoother_fixtures`; cause not investigated.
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
test/parity/occbin_nkm/run_matlab.sh make_pkf_noise         # needs pkf_branch_scan.csv (about 6 minutes)
test/parity/occbin_nkm/run_matlab.sh make_mode_fixtures
test/parity/occbin_nkm/run_matlab.sh evaluate_points
test/parity/occbin_nkm/run_matlab.sh make_smoother_fixtures
SCAN_EXTRA=1000 test/parity/occbin_nkm/run_matlab.sh scan_smoother_branches
test/parity/occbin_nkm/run_matlab.sh make_smoother_branch_fixtures
test/parity/occbin_nkm/run_matlab.sh make_tools_fixtures    # occbin_write_regimes, smoother2histval (about 1 minute)
test/parity/occbin_nkm/run_matlab.sh make_mcmc_fixtures      # smoother after an MCMC (about 3 minutes)
test/parity/occbin_nkm/run_matlab.sh make_smoother_option_fixtures   # occbin_setup smoother options (about 12 minutes)
test/parity/occbin_nkm/run_matlab.sh time_matlab
```

All fourteen need MATLAB R2026a and Dynare 7.2 (CLAUDE.md §6). Recorded on 2026-12-19 with MATLAB
Dynare 7.2 (`/Applications/Dynare/7.2-arm64`), MATLAB R2026a Update 3, Apple M4.
