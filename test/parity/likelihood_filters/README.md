# Kalman filters of the likelihood: MATLAB Dynare 7.2 reference fixtures

Targets for the filters of `estimation`'s likelihood (`src/estimation/likelihood.jl`, `filter_loglikelihood!`):
`kalman_algo` 0 to 4, `lik_init` 1 and 3 (`diffuse_filter`), `use_univariate_filters_if_singularity_is_detected`,
`presample`, measurement errors (uncorrelated and correlated) and missing observations. MATLAB R2026a (26.1.0.3276743,
Update 3), Dynare 7.2 (arm64), Apple M4 Mac mini, 2026-12-21; `./run_matlab.sh`. Tolerance:
`|Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)` for the log likelihood and for each per-period contribution.
Test: `test_likelihood_filters.jl`. The steady-state filter (`riccati_tol`) has its own fixtures, added on 2026-12-21
(section "Steady-state filter" below); the fixtures above are unchanged.

## How the fixtures are made (make_fixtures.m)

Each `.mod` runs with `estimation(..., mode_compute=0, mh_replic=0)` (for `dynare_estimation_init.m`); then
`dsge_likelihood.m` is called at fixed parameter points as the objective of `dynare_estimation_1.m` (as
`../sw2007/eval_point.m`) with the options of each variant set in `options_`, and `options_.riccati_tol = -1` (the
full Kalman filter in every period, Dynare.jl's default until 2026-12-22; the test sets the same; the switch to the steady-state filter has its own fixtures,
section "Steady-state filter"). Stored: the log likelihood (`-fval - log prior`) and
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

## Steady-state filter (`riccati_tol`), added 2026-12-21

MATLAB's filters stop the Riccati recursion once the gain has converged (`options_.riccati_tol`, default 1e-6):
`kalman_filter.m`, `missing_observations_kalman_filter.m` and `univariate_kalman_filter.m` set
`notsteady = max(abs(K(:) - oldK)) > riccati_tol` at the end of each period (`oldK = Inf` before the first test, so the
earliest switch comes after the second period; with missing observations only from `no_more_missing_observations` on,
the period after the last one with a missing observation, `describe_missing_data.m`; MATLAB's `max` skips NaN, and the
univariate filter's gain starts as NaN and keeps a column whose forecast error variance is at most `kalman_tol`), and
`kalman_filter_ss.m` or `univariate_kalman_filter_ss.m` runs the remaining periods with the last gain (multivariate:
the last `inv(F)` and `log det F`; univariate: the gains recomputed in each period from the frozen predicted variance,
without symmetrisation). The diffuse filters never switch (`kalman_filter_d.m` takes no `riccati_tol`;
`missing_observations_kalman_filter_d.m` takes it and doesn't use it): only the filter that follows the diffuse
periods does, its test starting at its first period. The univariate rerun after a singular forecast error variance
gets the same `riccati_tol` (`dsge_likelihood.m`).

Fixtures: `make_fixtures_riccati.m` (`./run_matlab.sh make_fixtures_riccati`; MATLAB R2026a, Dynare 7.2 arm64, Apple
M4 Mac mini, 2026-12-21) writes `fixtures_riccati_values.csv` and `fixtures_riccati_info.csv` (same formats as above)
and the input `fs2000_data_missing_early.csv` (`gy_obs` missing in rows 2 and 9, `gp_obs` in 5 and 20, so that the
test starts in period 21 and the switch period moves with the tolerance; model `fs_lf_missing_early.mod`). Variants:
the names of make_fixtures.m with `_r6` (`riccati_tol = 1e-6`, MATLAB's default) or `_r4` (1e-4); SW2007 also `_r3`
(1e-3) and `_r2` (1e-2), because it doesn't switch within its 230 periods with 1e-6 or 1e-4. Runs: `fs_lf` (`ka0`,
`ka0_nouni`, `ka2`, `ka2_pre4`, `li3_ka3`, `li3_ka4`), `fs_lf_me`, `fs_lf_mecorr`, `fs_lf_missing` (`ka0`, `ka2`,
`li3_ka3`, `li3_ka4`), `fs_lf_missing_early` (as `fs_lf`), `sw_lf` (`ka0`, `ka2`, `li3_ka0`, `li3_ka4`), the trend
models (`li3_ka0`, `li3_ka3`, `li3_ka4`, `li3_ka3_pre1`, `li3_ka4_pre3`), at the points of make_fixtures.m.

The first period of the steady-state filter is recorded in a second pass of each evaluation: `kalman_filter_ss.m` and
`univariate_kalman_filter_ss.m` are shadowed by wrappers (folder `riccati_probe` of the temporary run folder, on the
path for that pass only) that record their argument `start` and call unchanged copies of the installed files; the
script asserts that the second pass gives the same `fval`, `info` and `DLIK` bit for bit. Rows `run,switch,<tag>,<m|u><start>`
(m: multivariate, u: univariate steady-state filter) or `none`. Dynare.jl reports the same period in
`ssws.steady_state_start[]` (`nobs + 1`: none) and the test requires it to be equal.

What MATLAB does on these points: at the fs2000 mode no filter switches with 1e-6 (192 periods), with 1e-4 the
multivariate filter switches in period 170 and the univariate one in 164; at the prior mean in 172 / 163 (1e-6) and
120 / 111 (1e-4). At the singular `gam` points the univariate rerun switches in period 4: the forecast error variance
of `gp_obs` is below `kalman_tol` in every period (its contributions are 0), so that column of the gain stays NaN and
MATLAB's `max` compares the other column only (this exercises the NaN rule). With the last gap of `fs_lf_missing` in row 100 the switch comes late or not at all; with `fs_lf_missing_early`
it comes in period 23 at the singular points (the test starts in period 21). SW2007 switches only with 1e-3 (182 at
the mode) or 1e-2 (49).

Results (Dynare.jl with KalmanFilterTools da29db9, 0.1.11-DEV, 2026-12-21): the 1812 checks pass: log likelihood,
every contribution and the switch period, equal to MATLAB's in all 360 evaluations with info 0 (12 more are MATLAB's
info 50, `-Inf` in Dynare.jl). Largest gaps: fs2000 7.2e-10 at the singular `gam` points (values about -4e6; at the
mode and the prior mean 3.1e-12), SW2007 4.0e-12, the trend models 3.4e-14. With `riccati_tol` off the 270
evaluations of the fixtures above give the same log likelihoods and contributions bit for bit as KalmanFilterTools
2d4227e.

## Steady-state filter: lik_init = 2 and a badly scaled forecast error variance, added 2026-12-22

Two paths that the fixtures above don't reach, now that the switch is Dynare.jl's default (`riccati_tol = 1e-6`, as
MATLAB). Fixtures: `make_fixtures_riccati2.m` (`./run_matlab.sh make_fixtures_riccati2`; MATLAB R2026a, Dynare 7.2
arm64, Apple M4 Mac mini, 2026-12-22; same code, formats and probe as `make_fixtures_riccati.m`) writes
`fixtures_riccati2_values.csv`, `fixtures_riccati2_info.csv` and the input `fs2000_data_scaled.csv`.

- `lik_init = 2` (`Harvey_scale_factor` times the identity as the initial variance, `dsge_likelihood.m`): variants
  `li2_ka0` (multivariate filter) and `li2_ka2` (univariate), on `fs_lf` with `_rf` (`riccati_tol = -1`), `_r6`, `_r4`
  at the five fs2000 points, and on `sw_lf` with `_r6` to `_r2`. MATLAB treats it as `lik_init = 1`: the same test of
  the gain from the first period (`kalman_filter.m`, `univariate_kalman_filter.m`).
- `fs_lf_scaled.mod`: fs2000 with `gy_obs` multiplied by 1e7 in its measurement equation, its steady state and the
  data. The forecast error variance then has `rcond(F)` = 1.2e-15 at the prior mean (rescaled: 0.09): MATLAB's `kalman_filter.m` finds `rcond(F) <
  kalman_tol`, checks `F` rescaled by its diagonal (well conditioned) and inverts it rescaled, testing the gain as
  usual; KalmanFilterTools' `kalman_likelihood` (after the same MATLAB test, which passes) takes its own per-period
  univariate step whenever the squared ratio of the smallest to the largest diagonal element of the Cholesky factor
  is below 1e-12: it computes no gain in that period and restarts the switch test. Variants `ka0` and `ka2` with
  `_rf`, `_r6`, `_r4` at the five fs2000 points. (A first run of the script, the same day, had `ka0` at the mode and
  the prior mean only; it was rerun with every case on 2026-12-22, project rule: no case is dropped because it fails.
  The rows of the first run came out bit for bit the same.)

Results (Dynare.jl with KalmanFilterTools da29db9, 2026-12-22, `riccati_tol = 1e-6` the default): 294 checks pass,
86 are `@test_broken` (each check that misses 1e-9; the measured gaps are in `test_likelihood_filters.jl`).

- `lik_init = 2`: at the mode and the prior mean of fs2000 and at both SW2007 points every log likelihood,
  contribution and switch period is MATLAB's (largest gaps 7.6e-12 on fs2000, 9.1e-12 on SW2007; MATLAB switches in
  periods 177 and 125 (multivariate) and 168, 172, 116 (univariate) on fs2000, 145, 121, 43, 60 and 155, 120, 45, 57 on
  SW2007 with 1e-3 and 1e-2). At the singular `gam` points the switch period of the univariate rerun is MATLAB's
  (periods 7 to 10), but the values differ by 1.3e-5 to 7.2e-5 relative (log likelihoods about -7e10 to -4e12), with
  the full filter (`_rf`) as much as with the switch: not a gap of the switch, cause not established (at `lik_init = 1`
  these points agree within 7.2e-10). Those 36 value checks are `@test_broken`.
- `fs_lf_scaled`, not the switch (they miss with `_rf` too; cause not established; perhaps the scaling by 1e7, `v` of
  order 1e5 and `F` of order 1e10, leaves these values to rounding): at the three singular `gam` points, both
  variants and every `riccati_tol`, log likelihood gaps 3.4e-9 to 1.5e-8 and contribution gaps 3.9e-7 to 2.0e-6
  (values about -3.7e5), while the switch period of the univariate rerun (period 3) is MATLAB's (36 value checks
  `@test_broken`); `ka2` at the mode and the prior mean, contributions 1.4e-9 and 6.9e-9 (6 checks `@test_broken`; log
  likelihoods within 2e-11, no switch in MATLAB either).
- `fs_lf_scaled`, the switch: with the full filter Dynare.jl's per-period univariate step gives MATLAB's log
  likelihood and contributions with `ka0` at the mode and the prior mean, and where MATLAB doesn't switch (mode, 1e-6)
  everything agrees: largest gap 5.6e-10 (a margin of less than 2 against the tolerance; measured on the M4 only).
  Where MATLAB's multivariate filter switches (prior mean in period 172 with 1e-6; mode in 170 and prior mean in 120
  with 1e-4) Dynare.jl never switches: KalmanFilterTools' univariate step computes no gain, so its switch test never
  sees two gains in a row (the squared ratio of the diagonal of the Cholesky factor of F, KalmanFilterTools' `rcond`,
  is 1.3e-14 in the first period at the prior mean, below its threshold 1e-12; Dynare.jl reports no switch in any of
  these evaluations). Gaps then: log likelihood 4.6e-10 (passes), 1.2e-9, 5.6e-7; contributions 1.1e-8, 8.6e-8,
  4.3e-6. These 3 switch checks and 5 value checks are `@test_broken`. A fix belongs to the KalmanFilterTools fork.
