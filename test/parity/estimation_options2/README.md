# Estimation options `prefilter`, `loglinear`, `logdata`, `filtered_vars`, `filter_covariance`, `filter_decomposition`, `mode_check`: MATLAB Dynare 7.2 reference fixtures

MATLAB R2026a (26.1.0.3276743, Update 3), Dynare 7.2 (arm64), Apple M4 Mac mini, 2026-12-21; `./run_matlab.sh`
(about 25 s of MATLAB, 35 s with start-up). Julia test: `test_estimation_options2.jl`. Tolerance:
`|Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)`; grid sizes, `NaN` positions, error messages exactly.

Every case is an `estimation` command run by `make_fixtures.m` on a copy `<run>_x.mod` of `<run>.mod` that sets
`options_.riccati_tol = -1` in a `verbatim` block (the full Kalman filter in every period; MATLAB's default switches to the
steady-state filter, and so does Dynare.jl's since 2026-12-22). Dynare.jl runs `<run>.mod` with the line
`options_.riccati_tol = -1;` inserted before its estimation command (the test sets -1 explicitly). All fs2000 cases use
`nobs=192, mode_compute=0, mode_file=fs2000_rho005_mode` (`../mode_file/`), `smoother, consider_all_endogenous`; SW2007
cases `first_obs=1, mode_compute=0`, `mode_file=usmodel_mode` (`../sw2007/`) except `sw_pref`.

## MATLAB routines (Dynare 7.2, `matlab/`)

- `utilities/dataset/makedataset.m` (l.143: `log` of the data with `loglinear` and without `logdata`; l.274: the mean
  `dataset_info.descriptive.mean = nanmean(data)`, after the log; l.290: `prefilter=1` demeans the data,
  `dseries.detrend` → `demean.m`).
- `estimation/dynare_estimation_init.m` l.210-217 (`filtered_vars` and `filter_step_ahead` imply each other,
  `nk = max(filter_step_ahead)`), l.547-560 (prefilter error) and `estimation/initial_estimation_checks.m` l.80, 273.
- `estimation/dsge_likelihood.m` l.204-212: the constant of the measurement equation, `SteadyState(mfys)` or its `log`
  with `loglinear` (`noconstant` stays 0, so with `prefilter=1` the demeaned data minus the (zero) steady state).
- `stochastic_solver/stochastic_solvers.m` l.349-370: `loglinear` rescales `ghx(i,j)*ys(j)/ys(i)`, `ghu(i,:)/ys(i)`.
- `kalman/DsgeSmoother.m`, `kalman/likelihood/missing_DiffuseKalmanSmootherH1_Z.m` (`P`, `PK`, `decomp`) and
  `kalman/store_smoother_results.m` l.135-228: constants (observed variables: the data mean with `prefilter=1`,
  otherwise `ys` or `log(ys)`), `Smoother.Variance`, `FilteredVariablesKStepAheadVariances`,
  `FilteredVariablesShockDecomposition` (declaration order), `Init_State_Vector = a0T + ys` (levels, also with
  `loglinear`).
- `estimation/mode_check.m` and `estimation/dynare_estimation_1.m` l.338-343 (after the mode search or with a mode file;
  not with `mode_compute=0` without a mode file). The values are `mcheck` in `<model>/graphs/<model>_check_plot_data.mat`.

## Files

| File | What it is |
|---|---|
| `fs2000_common.inc` | Copy of `../calib_smoother/fs2000_common.inc` (fs2000, rho005 prior, observation equations `... - 1`). |
| `fs2000_demeaned.inc` | Same, observation equations `gy_obs = dA*y/y(-1) - exp(gam)`, `gp_obs = (P/P(-1))*m(-1)/dA - mst/exp(gam)` (steady state 0): for `prefilter=1`. |
| `fs2000_gross.inc` | Same, `gy_obs = dA*y/y(-1)`, `gp_obs = (P/P(-1))*m(-1)/dA` (positive steady state): for `loglinear`. |
| `fs2000_gross_data.csv`, `fs2000_log_data.csv` | Written by `make_fixtures.m`: `1 +` the values of `../fs2000_likelihood/fs2000_data.csv`, and their `log`. |
| `<run>.mod` | The cases below. |
| `make_fixtures.m`, `run_matlab.sh`, `../_common/fx.m`, `../sw2007/eval_point.m` | Script, runner, helpers. |
| `make_noise.m`, `fixtures_mode_check_noise.csv` | The measured noise of the `mode_check` grid values (`./run_matlab.sh make_noise`, about 1.5 minutes; needs `fixtures_values.csv`, `fs2000_gross_data.csv`, `fs2000_log_data.csv`). Besides the moves and `noise_status`, the row `mode_check.nan_flips` counts, for each grid point, how many of the 4 perturbed runs change the NaN status of MATLAB's log posterior (base NaN and perturbed not NaN, or the reverse): a nonzero count means MATLAB's NaN or non-NaN at that point is not determined by the parameters to 1e-13 relative. Where MATLAB's base value is NaN, `mode_check.nan_flip_min` / `nan_flip_max` (log posterior) and `nan_flip_kernel_min` / `nan_flip_kernel_max` (log likelihood kernel) give the range of the perturbed runs' values that are not NaN (NaN if none), against which a finite Julia value there can be compared. |
| `fixtures_values.csv` | Ragged rows without header `run,object,name,values` (`%.17g`). |
| `fixtures_info.csv` | `run,kind,name,value`: options as MATLAB's code sees them, sizes, parameter names (MATLAB's order), mode_check grid sizes, errors. |

## Cases

| Run | Model | Options (besides the common ones) | Compared |
|---|---|---|---|
| `fs_pref` | fs2000 demeaned | `prefilter=1, filtered_vars, filter_step_ahead=[1:3], filter_covariance, filter_decomposition` | smoother (smoothed, updated, filtered of `m P c k y gy_obs gp_obs`, all shocks), `Smoother.Constant` (all variables; the observed ones get the data mean), `SteadyState`, `Init_State_Vector`, k-step ahead, `Smoother.Variance` (diagonals; full matrices in periods 1, 2, 193), k-step variances, shock decomposition of `y`, `gy_obs`; log likelihood, prior, posterior at the mode file's point and the prior mean |
| `fs_pref_error`, `sw_pref_error` | fs2000, SW2007 | `prefilter=1` | MATLAB's error (non-zero steady state of the observed variables) |
| `fs_loglin` | fs2000 gross | `loglinear` (data `fs2000_gross_data.csv`), `filter_step_ahead=[1:2], filter_covariance, filter_decomposition` | as `fs_pref` |
| `fs_logdata` | fs2000 gross | `loglinear, logdata` (data `fs2000_log_data.csv`), `filter_step_ahead=[1:2]` | smoother, likelihood |
| `fs_loglin_pref_error` | fs2000 gross | `loglinear, prefilter=1` | MATLAB's error (`log` of the steady state not zero) |
| `fs_filt` | fs2000 | `filtered_vars, filter_covariance, filter_decomposition` (`filter_step_ahead` becomes `1`) | smoother, variances, decomposition |
| `fs_filt3` | fs2000 | `filter_step_ahead=[1:3], filter_covariance, filter_decomposition` | same |
| `sw_filt` | SW2007 | `mode_file=usmodel_mode, filtered_vars, filter_step_ahead=[1:2], filter_covariance, filter_decomposition` | same (variables `y c inve dy dc robs pinfobs labobs`; decomposition of `y`, `dy`) |
| `sw_pref` | SW2007, `ctrend = constepinf = constebeta = constelab = 0` and removed from the estimated parameters (`estimated_params_remove`), so the observed variables have a zero steady state | `prefilter=1, filter_step_ahead=[1:2], filter_covariance`, no mode file: the smoother at the initial values | smoother, variances, likelihood at the initial values and the prior mean |
| `fs_mc` | fs2000 | `mode_check` (defaults: 0.5, symmetric, 20 points) | grid, log posterior, log likelihood kernel and mode of every parameter; `NaN` positions |
| `fs_mc_opts` | fs2000 | `mode_check, mode_check_neighbourhood_size=0.2, mode_check_symmetric_plots=0, mode_check_number_of_points=15` (odd: 15/2 = 7.5 steps) | same |
| `fs_mc_inf` | fs2000 | `mode_check, mode_check_neighbourhood_size=Inf, mode_check_symmetric_plots=0` | same; Dynare.jl through the function `mode_check` (see below) |
| `fs_mc_loglin` | fs2000 gross | `loglinear, mode_check, mode_check_number_of_points=8` | same |
| `sw_mc` | SW2007 | `mode_file=usmodel_mode, mode_check` (36 parameters) | same |

## Findings

1. `prefilter=1` is accepted only when the steady state of every observed variable is below 1e-9 in absolute value
   (its `log` with `loglinear`): fs2000 and SW2007 as distributed fail, hence the variants. The likelihood still
   subtracts the steady state from the demeaned data (`noconstant` is 0 in both branches of `dynare_estimation_init.m`).
2. With `prefilter=1` the smoothed, updated, filtered and k-step ahead values of the **observed** variables get the data
   mean as constant (`Smoother.Constant`), the other variables their steady state.
3. With `loglinear`, `SmoothedVariables` etc. are logarithms (constant `log(ys)`), `Smoother.SteadyState` is in levels, and
   `Init_State_Vector` adds the level steady state to a log deviation (`store_smoother_results.m` l.200), ported as is.
   `fs_loglin` and `fs_logdata` agree (the same data, logged by MATLAB or read in logs).
4. `mode_check` with an infinite bound or a zero mode (fs2000: `gam`, `mst` with normal priors, the two `stderr` with
   inverse gamma priors) takes a branch that swaps the lower and upper bounds and replaces an infinite one by
   `-1e-6*huge_number = -10`; with symmetric plots the grid of `gam` runs from -10 to `2*gam+10`. Many points can't be
   evaluated there (`NaN`: `exit_flag = 0` of `dsge_likelihood`). Ported literally.
5. `mode_check_neighbourhood_size=Inf` (documented in the manual) works in MATLAB, but the preprocessor writes `Inf`
   into its JSON output, which is not valid JSON: Dynare.jl's parser can't read such a `.mod` yet (see the report to the
   lead); the case is tested through `Dynare.mode_check(...; neighbourhood_size = Inf)`.
6. `mode_check_nolik` is not an option of `estimation` in 7.2's preprocessor (syntax error).
7. SW2007 can't be used for `loglinear` (a linearized model with zero or negative steady states).

8. Grid points where Dynare.jl and MATLAB disagree (`@test_broken` in the Julia test, with the measured gaps). A diagnostic
   MATLAB run of `dsge_likelihood` at these points (2026-12-21, not a fixture) gave: (a) `mst < 0` in `fs_mc`, `fs_mc_opts`,
   `fs_mc_inf`: MATLAB evaluates the model (info 0, real steady state with `m = mst < 0`, log posterior -2.2e6 to -2e10);
   Dynare.jl's `log` of the negative `m` raises an error (NaN). (b) `gam = 8` to `10` in `fs_mc`: MATLAB's multivariate
   filter fails (info 50 when `use_univariate_filters_if_singularity_is_detected = 0`) and `dsge_likelihood.m` reruns the
   univariate filter (same value as `kalman_algo = 2`); in Dynare.jl the forecast error variance of period 1 is numerically
   singular (rcond 5e-15 to 2e-18) and the multivariate filter ran through until the singularity check and the
   univariate fallback were ported (2026-12-21, `../likelihood_filters`): these three points are now tested. (c) `alp = 0.68` to `0.81` in `fs_mc_inf` (diagnosed 2026-12-21). MATLAB stops at 0.81 with info 7: one pair
   (alpha, beta) of `mjdgges` has both `|alpha|` and `|beta|` at most `qz_zero_threshold = 1e-6` (an eigenvalue close
   to 0/0). LinearRationalExpectations makes the same test since 0.5.9-DEV (`QZZeroEigenvalueException`, error code 7
   in the estimation's objective), and the point is tested: NaN on both sides. The pencil is numerically singular there
   (entries up to 9e5, `k` = 8.8e7 in the steady state): MATLAB's own pencil, Julia's, and Julia's Jacobian in MATLAB's
   layout each have a 0/0 pair, though not the same one. At 0.68 and 0.74 neither
   side has a 0/0 pair; the near-unit eigenvalue is ill-conditioned (alpha and beta about 3e-4 at 0.74 in MATLAB) and
   depends on how the pencil is laid out. Until LinearRationalExpectations 0.5.9-DEV, the current value of the variable
   with a lag and a lead (`P`) was in `D`, where MATLAB (`dyn_first_order_solver.m`) puts it in `E`: the root at 0.74 was
   0.9945863 against MATLAB's 0.9945297, and the relative gaps 5e-9 (0.68) and 4.3e-3 (0.74). Since 0.5.10-DEV the
   pencil is built in MATLAB's layout (same D and E, rows and columns, checked against MATLAB on a small model in the
   package's tests): the pairs are MATLAB's to rounding, the root at 0.74 is 0.99452974, and the gaps are 2.4e-10 (0.68,
   now tested) and 2.1e-6 (0.74). Both are within the noise of the points: when `alp` moves by k 1e-13 relative
   (k = -5..5), the log posterior moves by up to 4e-7 (MATLAB) and 3e-7 (Julia) relative at 0.68, and Julia's value
   differs from MATLAB's at the same k by up to 2e-7, so the agreement to 2.4e-10 at k = 0 is not robust; at 0.74 by up
   to 8e-5 in MATLAB and 1.3e-1 in Julia (some neighbours give 506.8 or 580.7 against MATLAB's 577.87 to 577.92; with
   the old layout Julia's spread was 7.5e-5). At 0.74 the pencil's rows from the QR decomposition of the static columns
   (rows 3 to 5) differ from MATLAB's by up to 8e-4 relative (equal to rounding at 0.68 and 0.81; cause not
   investigated). Since 2026-12-22 both points are listed as ill conditioned and checked with the measured-noise
   criterion decided by the user (`../measured_noise.jl`; log posterior and log likelihood kernel):
   `|Julia - MATLAB| <= 10 move + 1e-9 max(1, |MATLAB|)`, with `move` the largest change of MATLAB's value over 4
   evaluations of `dsge_likelihood` with every parameter (`M_.params` and the grid point's vector) multiplied by
   `1 + 1e-13 s`, `s = ±1` from a fixed seed (`make_noise.m`, `fixtures_mode_check_noise.csv`, every grid point of
   the five `mode_check` runs; the base evaluation reproduces `fixtures_values.csv` bit for bit). Moves 9.9e-5 at
   0.68 and 8.6e-2 at 0.74 (bounds 9.9e-4 and 0.86; on the M4 with Julia 1.12 the gaps are 2.1e-7 and 1.2e-3). Until then 0.74 was
   `@test_broken` and 0.68 `@test_broken` on x86_64 only. At 0.81 the 0/0 test fires on both sides but on different pairs (the pencil is numerically singular;
   the pairs below 1e-6 depend on the LAPACK's rounding). All other points (and every SW2007 point) agree within 1e-10.

## Not covered

The smoother after an MCMC with these options (raises an error in Dynare.jl), `prefilter` or `loglinear` with trends,
measurement errors, missing observations, `smoother_redux` with `prefilter`/`loglinear` (implemented, not compared),
`filter_covariance` with OccBin (error). `mode_check` after a mode search is compared with Dynare.jl's own `mode_compute=0`
path only (the modes differ from MATLAB's in the last digits).
