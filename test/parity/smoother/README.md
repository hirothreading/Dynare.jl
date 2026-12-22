# Parity test: the smoother of the estimation command

After the posterior mode (or with a mode file), MATLAB Dynare 7.2's `estimation` runs the classical
Kalman smoother (`frequentist_smoother`, true by default, even without the `smoother` option) and
stores `oo_.SmoothedVariables`, `UpdatedVariables`, `FilteredVariables`,
`FilteredVariablesKStepAhead` (`filter_step_ahead`), `SmoothedShocks`, `SmoothedMeasurementErrors`
and, with `smoothed_state_uncertainty`, `oo_.Smoother.State_uncertainty`. After an MCMC it runs
the classical smoother at the posterior mean, unless `smoother` asks for the posterior
(Bayesian) smoother. With `mode_compute = 0` and no mode file, it runs the smoother at the
initial values if `smoother` is given, and stops.

## Task notes

MATLAB files ported (Dynare 7.2, `matlab/`): `kalman/DsgeSmoother.m` (the multivariate smoother,
`lik_init = 1`), `kalman/store_smoother_results.m` (levels, k-step ahead array),
`kalman/save_display_classical_smoother_results.m` and the smoother calls of
`estimation/dynare_estimation_1.m`. Code: `src/estimation/smoother.jl` (`dsge_smoother`,
`SmootherResults`), `estimation_smoother!` in `src/estimation/estimation.jl`. The smoother runs
KalmanFilterTools' `kalman_smoother!` on the state vector of all endogenous variables (MATLAB uses
the state variables and the observed ones; the results are the same quantities).

- KalmanFilterTools dates shocks as Durbin and Koopman (eta_t moves the state from t to t + 1):
  Dynare's shock of period t is its eta_{t-1}, and the first period's is `Q R' r_0`. The older
  `calib_smoother` (`src/filters/kalman/kalman.jl`) stores KalmanFilterTools' dating, one period
  off (not fixed here; see PORTING_STATUS.md).
- KalmanFilterTools 0.1.6 computes the smoothed state variance wrongly (N_t for N_{t-1} in Durbin
  and Koopman 4.44, the predicted variance in the last period). Fixed in the fork
  `hirothreading/KalmanFilterTools.jl` (branch `smoothed-state-variance`, 0.1.7-DEV), used through
  `[sources]` in `Project.toml`. `[sources]` applies to Dynare.jl's own project and to
  `Pkg.test()`, not to the `test/` environment: run this test with `--project=..` or
  `Pkg.test()`.
- Not ported: the posterior smoother (`smoother` with `mh_replic > 0`, an error), the OccBin
  smoothers, models with unit roots (diffuse smoother), `filter_covariance`,
  `filter_decomposition`, `smoother_redux`, `consider_all_endogenous_and_auxiliary`,
  `consider_only_observed`; they raise an error when asked for, and the default smoother run after
  estimation skips them with a message. Dynare.jl stores every endogenous variable; MATLAB stores
  the variables listed after `estimation` or selected by `consider_all_endogenous`, and the
  observed ones (the same values).

## Fixtures

`make_fixtures.m` (through `run_matlab.sh`, under a minute): fs2000_rho005 at MATLAB's mode
(`../mode_file/fs2000_rho005_mode.mat`, `mode_compute = 0`) with `smoother`,
`consider_all_endogenous`, `filter_step_ahead = [1:3]`, `smoothed_state_uncertainty` and
`riccati_tol = -1` (the full Kalman filter in every period; Dynare.jl's default is MATLAB's 1e-6 since
2026-12-22, and the test adds `options_.riccati_tol = -1;` to its copies too): `fixtures_fs2000.csv`.

## Criteria and tolerances (set before the comparison through the estimation command)

| Check | Tolerance | Why |
|---|---|---|
| Smoothed, updated, filtered and k-step ahead variables, smoothed shocks | `abs(Δ) <= 1e-9 max(1, abs(MATLAB))` | The same filter and smoother on the same data and parameters; rounding only. |
| `State_uncertainty` (diagonal in all periods, full matrix in periods 1, 96, 192) | `abs(Δ) <= 1e-9 max(1, abs(MATLAB))` | As above, once KalmanFilterTools is fixed (fork). |
| Smoother without the `smoother` option, at the mode; at the initial values with `mode_compute = 0` and no mode file; error with `smoother` and `mh_replic > 0` | runs / error | As MATLAB's `dynare_estimation_1.m`. |

## Results (2026-12-20, M4 Mac mini, Julia 1.12, `--check-bounds=yes`)

16 pass. Largest relative gaps: smoothed variables 6.3e-14, updated 6.6e-14, filtered 6.6e-14,
k-step ahead 6.7e-14, shocks 1.5e-14, state uncertainty 2.3e-12 (0.31 with KalmanFilterTools
0.1.6).

## smoother_redux on fs2000 (MATLAB 7.2)

`make_fixtures.m` also runs the same estimation with `smoother_redux` added (`fs2000_smoother_redux.mod`,
written in the temporary folder) and writes `fixtures_fs2000_redux.csv` (0.95 MB; same fields as
`fixtures_fs2000.csv` but k-step steps 1 and 3 only; `State_uncertainty`: diagonal in all periods and
the full matrix in periods 1, 96 and 192) and `redux_checks.txt` (redux against the full run, same
point, same data, MATLAB R2026a, 2026-12-20). `fixtures_fs2000.csv` is regenerated unchanged
(byte-identical).

On this **linear** model `smoother_redux` agrees with the full smoother in everything, including
`State_uncertainty`: smoothed 4.3e-14, updated and filtered 3.6e-14, shocks 1.7e-15, k-step ahead
3.6e-14, state uncertainty 1.4e-13 (no entry of the 43 200 differs by more than 1e-10). This is
unlike the OccBin NKM model, where the redux `State_uncertainty` is zero outside the restricted state
vector (`../occbin_nkm/README.md`, "smoother_redux"): the non-OccBin branch of `DsgeSmoother.m`
reconstructs the uncertainty of the static variables (`sstate_uncertainty(static_var_list, ...)`),
the OccBin branch does not.
