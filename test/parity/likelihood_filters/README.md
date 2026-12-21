# Kalman filters of the likelihood: MATLAB Dynare 7.2 reference fixtures

Targets for the filters of `estimation`'s likelihood (`src/estimation/likelihood.jl`, `filter_loglikelihood!`):
`kalman_algo` 0 to 4, `lik_init` 1 and 3 (`diffuse_filter`), `use_univariate_filters_if_singularity_is_detected`,
`presample`, measurement errors (uncorrelated and correlated) and missing observations. MATLAB R2026a (26.1.0.3276743,
Update 3), Dynare 7.2 (arm64), Apple M4 Mac mini, 2026-12-21; `./run_matlab.sh`. Tolerance:
`|Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)` for the log likelihood and for each per-period contribution.
Test: `test_likelihood_filters.jl`.

## How the fixtures are made (make_fixtures.m)

Each `.mod` runs with `estimation(..., mode_compute=0, mh_replic=0)` (for `dynare_estimation_init.m`); then
`dsge_likelihood.m` is called at fixed parameter points as the objective of `dynare_estimation_1.m` (as
`../sw2007/eval_point.m`) with the options of each variant set in `options_`, and `options_.riccati_tol = -1` (the
full Kalman filter in every period: Dynare.jl has no steady-state filter; porting MATLAB's switch to
`kalman_filter_ss.m`/`univariate_kalman_filter_ss.m` would need the convergence test on the gain, `max(abs(K - oldK)) <
riccati_tol`, in each filter and the steady-state recursions). Stored: the log likelihood (`-fval - log prior`) and
dsge_likelihood's fourth output `DLIK(2:end)`: minus the log density of each period after the presample (with the
univariate filters one value per period and observed variable, MATLAB's `lik(:)`, period fastest; with missing
observations the columns of a period are filled from the first, as `univariate_kalman_filter.m` does), and `info(1)`,
`info(4)` or the error of each evaluation.

The variants (`options_` fields set): `ka0` (default: `kalman_algo = 0`, `lik_init = 1`,
`use_univariate_filters_if_singularity_is_detected = 1`), `ka0_nouni` (no univariate fallback), `ka1` to `ka4`
(`kalman_algo` with `lik_init = 1`: 3 and 4 run the multivariate filter, as 1), `ka2_pre4` (`presample = 4`), `li3_ka0`,
`li3_ka3`, `li3_ka4` (`lik_init = 3`, the diffuse filter), `li3_ka0_nouni`, `li3_ka3_pre1`, `li3_ka4_pre3`, and
`li3_ka1`, `li3_ka2` (errors). These set `dsge_likelihood`'s options directly; `dynare_estimation_init.m` also turns
`kalman_algo` 3 or 4 and `diffuse_filter` into `lik_init = 3` (Dynare.jl: `check_likelihood_options`).

| Run (`.mod`) | Model | Points |
|---|---|---|
| `fs_lf` | fs2000 (`../estimation_options2/fs2000_common.inc`, `../fs2000_likelihood/fs2000_data.csv`, 192 observations) | `mode` (`../mode_file/fs2000_rho005_mode.mat`), `prior_mean`, `mode_gam19` to `mode_gam21` (the mode with `gam` = 8.0, 9.0, 10.0: the grid points 19 to 21 of `mode_check` in `../estimation_options2`, `fs_mc`) |
| `fs_lf_me` | fs2000, measurement errors `stderr` 0.003 (`gp_obs`), 0.002 (`gy_obs`) | same |
| `fs_lf_mecorr` | the same, correlated (0.4): the univariate filters put them in the state vector | same |
| `fs_lf_missing` | fs2000, `fs2000_data_missing.csv` (written by make_fixtures.m: `gy_obs` missing in rows 1, 10, 100, `gp_obs` in rows 50, 51, 100) | same |
| `sw_lf` | Smets and Wouters (2007) (`../sw2007`), variants `ka0`, `ka0_nouni`, `ka2`, `li3_ka0`, `li3_ka4` | `mode` (`usmodel_mode.mat`), `prior_mean` |
| `tr_lf` | the trend model of `../trend_models` (`tr_common.inc`: a random walk with drift, `observation_trends; y (g);`, `data.csv`, `first_obs = 2`, 100 observations), `y` observed | `prior_mean`, `shifted` (the prior mean plus or minus 0.3 prior standard deviations) |
| `tr_lf_2obs` | the same, `y` and `infl` observed: `Finf` is singular, the multivariate diffuse filter stops and the univariate one runs | same |
| `tr_lf_2obs_me`, `tr_lf_2obs_mecorr` | with measurement errors (0.3, 0.1; correlated 0.5) | same |
| `tr_lf_missing` | 2 observed variables, `tr_data_missing.csv` (`infl` missing in rows 2, 3 (the diffuse periods), 60, `y` in 40, 60) | same |

## What MATLAB does (from the fixtures)

- fs2000 at `gam` = 8, 9, 10: the multivariate filter stops (`rcond(F) < kalman_tol`, info 50 with `ka0_nouni`) and
  dsge_likelihood.m reruns the univariate filter from the first period (`ka0` equals `ka2`). With measurement errors
  the forecast error variance is not singular.
- `lik_init = 3` with `kalman_algo` 1 or 2: an error ("The model requires Diffuse filter, but you specified a different
  Kalman filter. ...").
- The trend model with two observed variables: `Finf` is rank-deficient in the first period, `kalman_filter_d.m`
  stops and `univariate_kalman_filter_d.m` runs the diffuse periods; the multivariate filter takes the rest.
- With a correlated measurement error and the univariate diffuse filter, the state vector is augmented and, as in
  MATLAB's code, the multivariate filter that follows adds `H` to the forecast error variance as well.

## Files

| File | What it is |
|---|---|
| `*.mod`, `tr_common.inc`, `data.csv` (copy of `../trend_models/data.csv`) | the models |
| `make_fixtures.m`, `run_matlab.sh`, `../_common/fx.m` | script, runner (copies the inputs of the other folders), helper |
| `fixtures_values.csv` | ragged rows, no header: `run,point,<point>,x...` (MATLAB's parameter order), `run,loglik,<variant>/<point>,value`, `run,dlik,<variant>/<point>,values...` |
| `fixtures_info.csv` | `run,kind,name,value`: parameter names (`parameter`), `info(1) info(4)` of each evaluation, errors, sizes |
| `fs2000_data_missing.csv`, `tr_data_missing.csv` | inputs written by make_fixtures.m |

## Results (Dynare.jl with KalmanFilterTools 78b2416, 2026-12-21)

All 838 checks pass: 330 evaluations (loglik and every contribution of DLIK), the info 50 cases (`-Inf`) and the
`lik_init = 3` errors. Largest gaps: fs2000 7.2e-10 (at the singular `gam` points, where the log likelihood is about
-4e6), SW2007 4.0e-12, the trend model 2.8e-14. The default path (`kalman_algo = 0`, `lik_init = 1`, no singularity)
gives the same log likelihood bit for bit as before (fs2000 with and without measurement errors, SW2007, at the mode
and the prior mean).
