# The smoother of `estimation` with the diffuse filter, and `smoother2histval(outfile = ...)`: MATLAB Dynare 7.2 reference fixtures

MATLAB R2026a (26.1.0.3276743, Update 3), Dynare 7.2 (arm64), Apple M4 Mac mini, 2026-12-21; `./run_matlab.sh` (about 15 s
of MATLAB). Julia test: `test_estimation_options3.jl`. Tolerance: `|Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)`; names,
sizes and error messages exactly.

Every case is an `estimation` command (`mode_compute=0`, `mh_replic=0`, `smoother, consider_all_endogenous`) run by
`make_fixtures.m` on a copy `<run>_x.mod` that sets `options_.riccati_tol = -1` in a `verbatim` block (the full Kalman
filter; Dynare.jl's default is MATLAB's 1e-6 since 2026-12-22). Dynare.jl runs `<run>.mod` with the line
`options_.riccati_tol = -1;` inserted before its estimation command (the test sets -1 explicitly).

## MATLAB routines (Dynare 7.2, `matlab/`)

- `kalman/DsgeSmoother.m` l.213-232 and 279-340: with `lik_init = 3` (set by `diffuse_filter` or `kalman_algo` 3, 4),
  `compute_Pinf_Pstar.m` gives the initial variances; `kalman_algo` 0 or 3 runs `missing_DiffuseKalmanSmootherH1_Z.m`
  (multivariate), `kalman_algo = 4` runs `missing_DiffuseKalmanSmootherH3_Z.m` (univariate); when H1_Z fails (a singular
  `Finf`, e.g. more observed variables than unit roots) it switches to H3_Z ("Switching to univariate filter").
- `kalman/store_smoother_results.m`: levels = deviation + steady state, plus, for the observed variables, the trend
  `g (first_obs + t - 1)` (`compute_trend_coefficients.m`); `FilteredVariablesKStepAhead(k, :, p)` = `aK + ys`, and for an
  observed variable the trend of period `p` in periods `k + 1` to `nobs + k`.
- `smoother2histval.m` and `dseries/src/@dseries/save.m` (format `mat`): `outfile` writes `dseries(data, '1Y', invars)`,
  `M_.orig_maximum_lag` rows, as variables `INIT__`, `FREQ__`, `NAMES__`, `TEX__`, `OPS__`, `TAGS__`, `DATA__`.

## Files

| File | What it is |
|---|---|
| `tm_common.inc` | The trend model of `../trend_models/calib1_matlab.mod` (`ypot` a random walk with drift `g`, `observation_trends; y (g);`, `steady_state_model`, `steady(nocheck)`) without its `stoch_simul` and `calib_smoother`, with `estimated_params` (`rho`, `phi`, `stderr eg`, initial values 0.75, 0.12, 0.9). |
| `fs2000_common.inc` | Copy of `../calib_smoother/fs2000_common.inc`. |
| `<run>.mod` | The cases below. |
| `make_fixtures.m`, `run_matlab.sh`, `../_common/fx.m`, `../sw2007/eval_point.m` | Script, runner, helpers. Inputs from other folders: `../trend_models/data.csv`, `../fs2000_likelihood/fs2000_data.csv`, `../mode_file/fs2000_rho005_mode.mat`. |
| `fixtures_values.csv` | Ragged rows without header `run,object,name,values` (`%.17g`). |
| `fixtures_info.csv` | `run,kind,name,value`: options as MATLAB's code sees them, whether MATLAB printed "Switching to univariate filter", sizes, parameter names, the contents of the `smoother2histval` files. |
| `matlab_fs_hv_42.mat`, `matlab_fs_hv_swap.mat`, `matlab_fs_hv_last.mat` | The files MATLAB's `smoother2histval(outfile=...)` wrote in `fs_s2h`. |

## Cases

| Run | Model | Options | Compared |
|---|---|---|---|
| `tm_est` | trend model, `varobs y`, `first_obs=2` (data `../trend_models/data.csv`) | `diffuse_filter, filtered_vars, filter_step_ahead=[1:3]` (H1_Z) | smoothed, updated, filtered variables, shocks, k-step ahead (all variables), `Smoother.Constant`, `SteadyState`, `TrendCoeffs`, `Trend`; log likelihood, prior, posterior at the initial values and the prior mean |
| `tm_est_ka4` | same | `kalman_algo=4, filter_step_ahead=[1:2]` (H3_Z) | same |
| `tm_est_2obs` | trend model, `varobs y infl` | `diffuse_filter, filter_step_ahead=[1:2]`; MATLAB switches to H3_Z | same |
| `fs_diffuse` | fs2000 (stationary), mode file | `diffuse_filter, filter_step_ahead=[1:3]` | smoother; also against `fs_nodiffuse` |
| `fs_nodiffuse` | fs2000, mode file | `filter_step_ahead=[1:3]` | reference for `fs_diffuse` |
| `fs_s2h` | fs2000, mode file | then `smoother2histval(period=42, outfile=fs_hv_42)`, `smoother2histval(invars=(k c e_a), outvars=(c k e_a), outfile=fs_hv_swap)`, `smoother2histval(outfile=fs_hv_last)`, `histval_file(datafile='fs_hv_42.mat')` | the three files (variables, `INIT__`, `FREQ__`, names, values); `M_.endo_histval`, `M_.exo_histval` after `histval_file` |

## Findings

1. On fs2000 (stationary) the diffuse filter has no diffuse period: MATLAB's `fs_diffuse` and `fs_nodiffuse` smoothers agree
   (the Julia test prints the gap), and Dynare.jl's diffuse smoother matches both.
2. `kalman_algo = 4` (univariate H3_Z) and the multivariate H1_Z give the same smoothed values here; Dynare.jl runs
   KalmanFilterTools' diffuse smoother (multivariate, univariate steps where `Finf` is singular) for both, and matches
   MATLAB's H3_Z results (`tm_est_ka4`, `tm_est_2obs`) at the tolerance.
3. MATLAB names the columns of the `smoother2histval` file after `invars`, not `outvars` (`fs_hv_swap`: `k c e_a`, with
   the values of `k`, `c`, `e_a`); the default columns follow `fieldnames(oo_.SmoothedVariables)`, i.e. MATLAB's decision
   rule order, then the shocks. Dynare.jl writes the same names in declaration order: same set of variables, same
   values. A directory in `outfile` is joined to the file name without a separator (`[dir fname]`), ported as is.
4. `INIT__ = '1Y'`, `FREQ__ = 1`; `OPS__` and `TAGS__` are empty, `TEX__` holds the names with `_` escaped.
5. Read back by `histval_file`, the file gives MATLAB's `M_.endo_histval` and `M_.exo_histval` except for the auxiliary
   variable of fs2000's lead (`AUX_ENDO_LEAD_66`): MATLAB's `dynamic_set_auxiliary_series` leaves it NaN, Dynare.jl's
   `histval_file` (src/initialization.jl) stores 0 (`@test_broken`; no simulation uses that value).
6. NKM (OccBin smoother): Dynare.jl's file from `../occbin_nkm/nkm_pkf_smoother_histval_outfile.mod` is compared with
   MATLAB's file from the same `.mod`, `../small_commands/nkm_histval_42.mat` (no new MATLAB run).

## Not available on the diffuse path in Dynare.jl (raise an error or are NaN)

`oo_.Smoother.Init_State_Vector` (KalmanFilterTools returns no smoothed state of period 0 for the diffuse smoother:
`initial_state` is NaN; `@test_broken` in the test), `filter_covariance`, `filter_decomposition`,
`smoothed_state_uncertainty`, `smoother_redux`, `loglinear`, `prefilter = 1`, the `forecast` and `moments_varendo` options,
the smoother after an MCMC (errors, tested). Models with trends are estimated only with the diffuse filter.
Not covered: measurement errors and missing observations on the diffuse path.
