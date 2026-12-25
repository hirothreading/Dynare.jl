# Smets and Wouters (2007): coverage of features otherwise tested on fs2000

MATLAB R2026a (26.1.0.3276743, Update 3), Dynare 7.2 (arm64, stock files through `use_stock_dynare72`), Apple M4 Mac
mini, 2026-12-25; `./run_matlab.sh` (under a minute of MATLAB). Julia test: `test_sw2007_coverage.jl`. Tolerance:
`|Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)` for every deterministic number, the same NaN pattern. No mode search and
no MCMC: every case starts at `../sw2007/usmodel_mode.mat` (`mode_compute = 0`). Model, data and mode file:
`../sw2007` (`sw2007_common.inc`, `usmodel_data.csv`, `usmodel_mode.mat`), copied by the launcher and the test.

## Files

| File | What it is |
|---|---|
| `sw_cov_*.mod` | The cases below. |
| `make_fixtures.m`, `run_matlab.sh` | Script and launcher (`ONLY=run1,run2` and `OUT_DIR` for a partial run). |
| `usmodel_data_missing.csv` | Input written by the script: the SW data with NaN in rows 1 (`dy`), 2-3 (`pinfobs`), 5 (`robs`), 100 (every series), 100-103 (`labobs`), 180 (`dw`), 181 (`dc`, `dinve`). |
| `fixtures_values.csv` | Ragged rows without header `run,object,name,values` (`%.17g`). |
| `fixtures_info.csv` | `run,kind,name,value`: parameter names, `info(1)`, the first period of the steady-state filter (`switch`: `m<period>` multivariate, `u<period>` univariate, `none`), errors, the options MATLAB left, which `oo_` fields exist, sizes. |
| `matlab_sw_cov_hv.mat` | The file MATLAB's `smoother2histval(outfile = sw_cov_hv)` wrote. |

## Cases

| Run | What it tests |
|---|---|
| `sw_cov_lik_missing` | `dsge_likelihood` with missing observations at the mode, the prior mean and the initial values: `kalman_algo` 0 and 2 with `riccati_tol` off, 1e-6, 1e-3, 1e-2; `lik_init = 3` with `kalman_algo` 0 (1e-6) and 4 (1e-2). Log likelihood, per-period contributions, switch period. |
| `sw_cov_lik` | The same on the full data for the variants `../likelihood_filters` doesn't have on SW: `kalman_algo` 1, 3, 4 (options set directly: `lik_init = 1`), no univariate fallback (1 and 2), `presample = 4` (0 and 2; diffuse 3 and 4), `lik_init = 3` with `kalman_algo` 3, 0 without fallback, 1 and 2 (errors). |
| `sw_cov_missing`, `_missing_ka2`, `_missing_redux` | `estimation` on the data with gaps: smoother, `filter_step_ahead = [1:2]`, state uncertainty (not `_ka2`), `smoother_redux`. |
| `sw_cov_ka1`, `_ka2`, `_ka2_pre4`, `_ka3`, `_ka4`, `_diffuse` | The filter options through the command (3, 4 and `diffuse_filter` give `lik_init = 3`): smoother, k-step forecasts, Laplace approximation, log likelihood at the mode. |
| `sw_cov_err_*` | MATLAB's errors: `diffuse_filter` with `kalman_algo` 1 or 2; `lik_init = 2` with `kalman_algo = 3` or `diffuse_filter`. |
| `sw_cov_s2h` | `smoother2histval(period = 100, outfile = sw_cov_hv)`, `histval_file`, `forecast(periods = 8)` (no `stoch_simul`): the file, `M_.endo_histval`, `M_.exo_histval`, `oo_.forecast`. |
| `sw_cov_s2h_direct` | `smoother2histval(period = 100)` without `outfile`, then the same `forecast`. |
| `sw_cov_redux` | `smoother_redux` with `filter_step_ahead` and state uncertainty. |
| `sw_cov_nofreq`, `_nofreq_fc` | `frequentist_smoother = false`: MATLAB stores no smoother field; with `forecast = 4` it stops with `Unrecognized field name "SmoothedVariables".` |

Thinned to keep the folder small: smoothed variables are the 14 of `../sw2007` or the 8 observed-and-`y`; updated,
filtered and k-step variables are those 8 or `y dy pinfobs robs`; the redux runs store every smoothed variable and state
variance, and the updated, filtered and k-step values of the static variables (which `smoother_redux` reconstructs)
and the 8.

## What MATLAB does

- With the gaps the steady-state filter starts at 1e-2 in periods 187 to 193 (the full data: 49) and never at 1e-3
  (the full data: 182, `../likelihood_filters`): the test of the gain starts after the last missing observation.
- A period with every series missing is accepted by every filter.
- SW2007 has no auxiliary variable (40 endogenous, 40 original): the difference of `../estimation_options3` on an
  auxiliary variable's `histval` doesn't arise here.

## Command variants (second round)

Variants of commands otherwise tested only on fs2000, on the same model, data and mode file. MATLAB R2026a
(26.1.0.3276743, Update 3), Dynare 7.2 (arm64, stock files through `use_stock_dynare72`), Apple M4 Mac mini,
2026-12-25; `./run_matlab_commands.sh` (about a minute of MATLAB). Julia test: `test_sw2007_commands.jl`. Tolerance:
`|Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)`, the same NaN pattern; the measured-noise criterion of
`../measured_noise.jl` for the `calib_smoother` runs at the calibration (below).

| File | What it is |
|---|---|
| `sw_cmd_*.mod` | The cases below. |
| `make_fixtures_commands.m`, `run_matlab_commands.sh` | Script and launcher (`ONLY=run1,run2`, `OUT_DIR`). The script writes copies of `dyn_saveas.m` (records the figures, `../posterior_graphs2/pg2_record_figure.m`) and `+conditional_forecasts/run.m` (records the draws, `../conditional_forecast/cf_randn.m`) into the temporary folder. |
| `commands_fixtures_values.csv`, `commands_fixtures_info.csv` | Values (`run,object,name,values`) and options, sizes, figure descriptions, errors (`run,kind,name,value`). |
| `commands_fixtures_noise.csv` | MATLAB's own movement at every point of the `calib_smoother` runs at the calibration (4 perturbed runs; the unperturbed rerun reproduces the fixtures bit for bit). |
| `commands_cf_draws.csv` | MATLAB's standard normal draws of `conditional_forecast`. |

| Run | What it tests |
|---|---|
| `sw_cmd_fc_histval` | `histval`, `stoch_simul`, `forecast(periods = 12, conf_sig = 0.68)` on a variable list. |
| `sw_cmd_est_fc_conf`, `_nosmoother` | `estimation(forecast = 8, conf_sig = 0.5)` on a variable list, with and without `smoother`. |
| `sw_cmd_fc_me`, `_est_fc_me` | Measurement errors on `dy` and `pinfobs` (a `shocks` block): the `forecast` command (with `histval`) and `estimation(forecast = 8)`, bands with and without the errors, and the arrays, panels and limits of the forecast graphs. |
| `sw_cmd_cs_ka2`, `_ka3`, `_ka4` | `calib_smoother` with `kalman_algo` 2, 3, 4, `filtered_vars`, `filter_step_ahead = [1:2]`. |
| `sw_cmd_cs_covdec` | `filter_decomposition`, `filter_covariance`, `filter_step_ahead = [1:2]`. |
| `sw_cmd_cs_window`, `_initstate` | `first_obs = 21, nobs = 100`; a `filter_initial_state` block. |
| `sw_cmd_cs_prior_mean`, `_prior_mode` | `parameter_set`. |
| `sw_cmd_cs_prefilter`, `_nobs_range` | MATLAB's errors (on this model `prefilter` is refused for the non-zero means). |
| `sw_cmd_mc` | `mode_check` with `neighbourhood_size = 0.2`, `symmetric_plots = 0`, `number_of_points = 15`: grid, log posterior, log likelihood kernel, mode. |
| `sw_cmd_sd_prior_mean` | `shock_decomposition(parameter_set = prior_mean)` without an estimation. |
| `sw_cmd_sd_epilogue` | `with_epilogue`: not supported by Dynare.jl (`@test_broken`); without the option, the model's variables are compared with MATLAB's. |
| `sw_cmd_cf_conf`, `_default`, `_histval`, `_calib` | `conditional_forecast` with `conf_sig = 0.5` and omitted, with `histval`, with `parameter_set = calibration` after `estimation`; `plot_conditional_forecast` (with and without `periods`) in the first two: the drawn arrays. |

`plot_shock_decomposition`'s selection (realtime, vintage, `type`, `flip`, `diff`) is checked on
`../shock_decomposition/sw_rt.mod`, without a MATLAB fixture, as that folder does on fs2000.

**The calibration runs of `calib_smoother` are ill conditioned.** At the calibration of `sw2007_common.inc`
(`crhoa = .9977`, `crhog = .9957`) MATLAB's own smoothed, updated and filtered `y` and `inve` move by up to 6e-9 when
the parameters move by 1e-13 (values of order 1 in series that reach 26 and 37). Every point of the six runs
(`ka2`, `ka3`, `ka4`, `covdec`, `window`, `initstate`) is compared with the measured-noise criterion, which keeps the
plain rule wherever ten times MATLAB's movement doesn't exceed it. The runs at the prior mean and mode meet the plain
rule with gaps of 1e-11.
