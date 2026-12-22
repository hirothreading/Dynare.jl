# Parity test: the MCMC options of the `estimation` command

Dynare.jl against MATLAB Dynare 7.2 for `mh_tune_jscale` (`mh_tune_guess`), `load_mh_file`,
`mh_recover`, `sub_draws`, `bayesian_irf` (`irf`, `relative_irf`, `irf_shocks`), `moments_varendo`
(`ar`, `conditional_variance_decomposition`, `contemporaneous_correlation`) and `forecast` after an
MCMC (`oo_.MeanForecast`, `oo_.PointForecast`). Test: `test_mcmc_options.jl`.

## Task notes

MATLAB files ported (Dynare 7.2, `matlab/`):

- `estimation/calibrate_mh_scale_parameter.m`, `utilities/estimation/tune_mcmc_mh_jscale_wrapper.m`
  (`mh_tune_jscale`; `src/estimation/mcmc.jl`: `calibrate_mh_scale_parameter`, `tune_mh_jscale`).
- `estimation/posterior_sampler_initialization.m` (the `load_mh_file` and `mh_recover` branches,
  `set_proposal_density_to_previous_value`), `posterior_sampler_core.m`, `load_last_mh_history_file.m`,
  `CutSample.m` (`src/estimation/mh_files.jl`, `posterior_sampler!` in `mcmc.jl`).
- `estimation/set_number_of_subdraws.m`, `get_posterior_subsample.m`, the choice of draws of
  `prior_posterior_statistics.m`, `PosteriorIRF.m`, `PosteriorIRF_core1.m`,
  `moments/compute_moments_varendo.m`, `estimation/posterior_analysis.m`,
  `dsge_simulated_theoretical_{covariance,variance_decomposition,conditional_variance_decomposition}.m`,
  `{covariance,correlation,variance_decomposition,conditional_variance_decomposition}_mc_analysis.m`
  (`src/estimation/posterior_analysis.jl`, which reuses `irf`, `theoretical_moments` and
  `conditional_variance_decomposition` of `src/stoch_simul.jl`).
- `estimation/prior_posterior_statistics_core.m` (forecasts per draw, `simulate_posterior_forecasts`)
  and `pm3.m` (`src/estimation/posterior_smoother.jl`).

Model: fs2000 (`../forecast/fs2000_common.inc` = `../fs2000_likelihood/fs2000_rho005.mod` without its
estimation command; data `../fs2000_likelihood/fs2000_data.csv`), at the mode and inverse Hessian of
`../mode_file/fs2000_rho005_mode.mat` (`mode_compute = 0`). `make_fixtures.m` adds
`options_.riccati_tol = -1` (MATLAB's full Kalman filter in every period; Dynare.jl's default is
MATLAB's 1e-6 since 2026-12-22, and the test adds the same line before the estimation command of
each fs2000 `.mod` it runs), and, in MATLAB only, MATLAB's serial sampler and, for the tuning cases,
`options_.mh_tune_jscale` fields the `.mod` file can't set.

## Randomness: every case is a replay

MATLAB's and Julia's random numbers differ, so the MATLAB run records what it draws, and Dynare.jl
computes from the same numbers. `make_fixtures.m` writes copies of five Dynare routines into
MATLAB's current folder, which MATLAB then uses; each draws the same numbers in the same order as
the original and records them:

| Copy of | Records | File |
|---|---|---|
| `distributions/rand_multivariate_normal.m` | each standard normal vector (tuning, initial points, proposals) | `normals_<case>.csv` |
| `estimation/posterior_sampler_iteration.m` | each proposal's log posterior and the uniform of its acceptance test (NaN: none drawn) | `iterations_<case>.csv` |
| `estimation/calibrate_mh_scale_parameter.m` | the same for each tuning proposal; scale, correction and acceptance rates at each update | `tune_<case>.csv`, `tune_step_*` in `fixtures_<case>.csv` |
| `estimation/get_posterior_subsample.m` | the two uniforms of each sub-draw (chain, draw), and the parameter draws it returns, per call (`bayesian_irf`, `moments_varendo`, `prior_posterior_statistics`) | `subsample_<case>.csv`, `subdraws_<case>.csv` |
| `estimation/prior_posterior_statistics_core.m` | the parameter draw of each smoother/forecast run; the shocks `randn(nxs,1,horizon)` of each `PointForecast` path | `ppsdraws_<case>.csv`, `fcnormals_<case>.csv` |

Other files: `fixtures_<case>.csv` (options, start, bounds, proposal covariance and its Cholesky
factor, last draws, posterior statistics, log marginal density, acceptance ratios),
`chains_<case>.csv` (MATLAB's draws, all sessions), `oo_<case>.csv` (the posterior objects of `oo_`,
one array per row, column-major; kernel densities left out), `metropolis_mo_load/` (MATLAB's MCMC
files after the first `mo_load` session: history file and one draw file per chain).

## Cases

| Case | `.mod` | Settings | What is compared |
|---|---|---|---|
| `mo_tune_a` | `mo_tune_a.mod` | `mh_tune_jscale=0.3, mh_tune_guess=0.5`, 2 × 200 draws; stepsize 100, maxiter 3000, c1 = c2 = 0.1 | the tuning converges (900 draws, 9 updates); the scale, every update and proposal; the chains with the tuned scale; posterior statistics |
| `mo_tune_b` | `mo_tune_b.mod` | `mh_tune_jscale` (target 0.33, guess `2.38/sqrt(9)`), 1 × 20 draws; stepsize 100, maxiter 300 | stops at maxiter; as above |
| `mo_tune_c` | `mo_tune_c.mod` | `mh_tune_jscale, mh_tune_guess=30`, 1 × 20 draws; stepsize 50, maxiter 200 | no draw accepted in the first steps: the scale is divided by 10, and MATLAB's correction of 0 then makes the scale 0 (the chain never moves; see Discrepancies); as above |
| `mo_load` | `mo_load.mod` | session 1: 2 × 300 draws (files kept in `metropolis_mo_load/`) | `load_mh_file` with `mh_replic = 0` on MATLAB's files: the draws and their posterior statistics |
| `mo_load_2` | `mo_load.mod` with `mh_replic=200, load_mh_file` | session 2: 200 more draws per chain | Dynare.jl reads MATLAB's files and continues the chains with MATLAB's random numbers: proposal, every proposal and draw, acceptance ratios of the session, statistics over the 500 draws |
| `mo_post` | `mo_post.mod` | 2 × 300 draws, `sub_draws=60`, `bayesian_irf, irf=8, moments_varendo, conditional_variance_decomposition=[1 4], contemporaneous_correlation, ar=2, smoother, forecast=5`, 5 variables listed | the three random sub-samples (draws chosen from MATLAB's uniforms); `oo_.PosteriorIRF.dsge`, `oo_.PosteriorTheoreticalMoments.dsge` (covariance, contemporaneous correlation, autocorrelations, variance and conditional variance decompositions), `oo_.MeanForecast`, `oo_.PointForecast` (MATLAB's shocks), `oo_.SmoothedVariables.Mean` |
| `mo_post1` | `mo_post1.mod` | 1 × 200 draws, `mh_drop=0.2, mh_conf_sig=0.8, bayesian_irf, relative_irf, irf_shocks=(e_m), irf=6, forecast=3, consider_all_endogenous` | default `sub_draws` = the 160 kept draws of the one chain: the forecasts use them in order, the IRFs a random sub-sample; IRFs, forecasts and smoothed variables of the 14 variables |

## Criteria and tolerances (set before the first comparison)

| Check | Tolerance |
|---|---|
| Normal vectors and uniforms used | exactly MATLAB's number |
| Log posterior of each proposal (tuning, sampler) | `-Inf` at the same proposals; abs 1e-6 where finite (the likelihood tolerance of `../fs2000_likelihood`) |
| Tuned scale, scale/correction/acceptance rates at each update | 1e-12 relative (same decisions, same formulas) |
| Draws of each chain | 1e-10 relative; the loaded draws equal |
| Acceptance ratios | equal |
| Posterior statistics of the parameters, from MATLAB's draws | 1e-10 relative; log marginal density abs 1e-8 (as `../mcmc`) |
| Sub-sampled parameter draws | equal to MATLAB's |
| Posterior IRFs, moments, forecasts, smoothed means (mean, median, variance, HPD bounds, deciles) | `|Julia − MATLAB| <= 1e-9 max(1, |MATLAB|)` |

Not parity tests (Dynare.jl's own files and random numbers): a run of 900 draws continued with
`load_mh_file` by 600 gives exactly the draws of one run of 1500; a run interrupted (in a chain
after its file was saved, or before) and completed with `mh_recover` gives exactly the
uninterrupted run's draws; `mh_recover` after a complete run raises MATLAB's error;
`load_mh_file` through the `.mod` file on MATLAB's files (with `mh_replic = 0`: MATLAB's draws and
posterior mean; with 200 more draws: 500 draws, the first 300 MATLAB's); the `.mod` files `mo_post`
and `mo_post1` run in Dynare.jl and store results of MATLAB's shapes; `mh_tune_jscale` with
Dynare.jl's random numbers gives a positive scale.

## Results

MATLAB R2026a (26.1.0.3276743, Update 3), Dynare 7.2 (arm64), Apple M4 Mac mini, 2026-12-21;
`./run_matlab.sh` (about 3 minutes; MATLAB may crash at exit with status 137 after the outputs are
complete: known). Julia 1.12, `--check-bounds=yes --threads=4`: 173 of 173 checks pass (about 26 s
after compilation), 2026-12-21.

- Tuning: Dynare.jl uses exactly MATLAB's normals and uniforms; `mo_tune_a` converges after 900 draws
  and 9 updates, scale 0.719389 as MATLAB's, `mo_tune_b` stops at 300 draws (0.579176), `mo_tune_c` ends
  at 0 after two divisions by 10, as MATLAB; every update equal within 1e-12; largest log posterior
  gap 6.0e-10; chains after the tuning within 4.4e-16.
- `load_mh_file`: MATLAB's 300 draws read exactly; the 2 × 200 continued draws within 2.2e-16 of
  MATLAB's, acceptance ratios of the session equal (0.275, 0.205); posterior statistics within
  2.0e-15, log marginal densities equal to 1e-8.
- `mo_post` (60 random draws): the three sub-samples equal MATLAB's; IRFs within 9e-15, covariance
  within 9e-15, autocorrelations within 1.2e-12, contemporaneous correlations, variance and
  conditional variance decompositions within 6.6e-13, `MeanForecast`/`PointForecast` within 3.5e-14,
  smoothed means within 7.5e-15.
- `mo_post1` (the 160 kept draws in order; IRFs on 160 random draws): IRFs (`relative_irf`) within
  6.2e-12, forecasts within 1.1e-13.
- Not parity: `load_mh_file`/`mh_recover` on Dynare.jl's files give bit-identical draws; the `.mod`
  files run; `kalman_algo = 2` and `kalman_algo = 1, use_univariate_filters_if_singularity_is_detected
  = 0` through the `estimation` command give MATLAB's log likelihood of `../likelihood_filters`
  (`ka2/mode`, `ka1/mode`; `ka1` keeps the default univariate fallback, which doesn't act at this
  point: `ka0` equals `ka0_nouni` there) within 1.1e-15, and `diffuse_filter` (`lik_init = 3`)
  MATLAB's `li3_ka0/mode` within 7.6e-16; an MCMC with `diffuse_filter` and `bayesian_irf` runs (no
  smoother: the diffuse smoother is not ported for the estimation command, and `smoother` with it
  raises an error); `mh_tune_jscale` through `mo_tune_b.mod` with MATLAB's defaults (about 6 s).

## Discrepancies between MATLAB's code and its manual (or common sense), followed here

- `calibrate_mh_scale_parameter.m`: after a step without any accepted draw the correction is 0,
  and `correction^rho * c^(1-rho)` keeps it 0 in every later step where `|c - 1| > 0.05`, so the
  scale becomes 0 (`mo_tune_c`) and the MCMC then never moves. Ported as is.
- `set_number_of_subdraws.m` flags `sub_draws` as too large only above the kept draws of all chains
  times the number of chains (it multiplies by the number of chains twice); the manual speaks of
  the available draws.
- `prior_posterior_statistics.m` compares `sub_draws` with the kept draws of one chain: when equal
  it uses the first `sub_draws` kept draws, chain after chain (all of chain 1 with several chains);
  otherwise, including the default `sub_draws` with two chains (all the kept draws), a random
  sub-sample with replacement. Before 2026-12-21 Dynare.jl used all the kept draws whenever there
  were at most 1200.
- `PosteriorIRF.m` always takes a random sub-sample, even when `sub_draws` equals the number of
  draws.
- `prior_posterior_statistics_core.m` draws the measurement errors of `PointForecastME` as
  `chol(H) * randn(nobs, horizon)` with MATLAB's upper Cholesky factor: their covariance is
  `chol(H) * chol(H)'`, which is `H` only when the measurement errors are uncorrelated. Ported as
  is; untested (no fixture model with measurement errors).
- In a MATLAB session, a `global` declared in the subfunction `simulate_posterior_forecasts` of the
  copy of `prior_posterior_statistics_core.m` stayed empty; `make_fixtures.m` records those shocks
  with `setappdata` instead (no effect on MATLAB's results).

## Smets and Wouters (2007)

Test: `test_mcmc_options_sw2007.jl` (about 27 s when run first, compilation included, 2026-12-22). The option
families of the fs2000 cases on the general functionality model, with short chains:
`../sw2007/sw2007_common.inc`, default set-up (`lik_init = 1`, no presample, the 230 observations of
`../sw2007/usmodel_data.csv`), 36 estimated parameters, at the mode and inverse Hessian of
`../mode_file/sw_newrat_mode.mat` (MATLAB's newrat mode, `mode_compute = 0`).

**Fixtures.** `make_fixtures_sw2007.m` (through `run_matlab_sw2007.sh`, about 35 s; needs
`../mode_file/sw_newrat_mode.mat`) records MATLAB's random numbers with the same five copies of
Dynare routines as `make_fixtures.m` (table above). Unlike the fs2000 cases, **MATLAB's default
options**, `riccati_tol = 1e-6` included (the script asserts it); the test sets
`riccati_tol = 1e-6` explicitly in the context it evaluates the log posterior with, so the replays
hold whatever Dynare.jl's default is. MATLAB's parallel sampler is off. Per case `<case>`:
`<case>.csv` (two `#` lines; option values and scalars as `quantity,values...`; `names` (MATLAB's
order of the parameters), `varlist`; an index `array,<name>,<offset>,<rows>,<columns>`) and
`<case>.f64` (the arrays, float64 little endian, column-major; binary to keep the folder small):
`start`, `lb`, `ub`, `invhess` (tuning and `sw_load` cases only: one mode file), `last_parameters`,
`proposal_chol` (`sw_load_2`: MATLAB's `record.ProposalCovariance`),
`posterior_statistics` (mean, median, variance, HPD bounds, deciles 1-9), `tune_steps`,
`chain_<b>` (MATLAB's `x2`, `logpo2` from the first draw of the session), `normals`, `iterations`,
`tune`, `subsample`, `subdraws` (call, parameters), `ppsdraws`, `fcnormals`, and `oo:<path>` (the
posterior objects of `oo_`; fields of endogenous variables not in the variable list left out).
`metropolis_sw_load/`: MATLAB's MCMC files after the first `sw_load` session. About 520 kB in all.

| Case | `.mod` | Settings | What is compared |
|---|---|---|---|
| `sw_tune_a` | `sw_tune_a.mod` | `mh_tune_jscale=0.3, mh_tune_guess=0.3`, 1 × 20 draws; stepsize 20, maxiter 200, c1 = c2 = 0.35 | the tuning converges (160 draws, 8 updates, scale 0.472794); every update and proposal; the chain with the tuned scale (no proposal accepted in its 20 draws, as MATLAB); posterior statistics |
| `sw_tune_b` | `sw_tune_b.mod` | `mh_tune_jscale` (target 0.33, guess `2.38/sqrt(36)`), 1 × 10 draws; stepsize 25, maxiter 50 | stops at maxiter (2 updates, scale 0.215465); as above |
| `sw_load` | `sw_load.mod` | session 1: 2 × 60 draws, `mh_jscale=0.3` (files in `metropolis_sw_load/`) | `load_mh_file` with `mh_replic = 0` on MATLAB's files: the draws and their statistics |
| `sw_load_2` | `sw_load.mod` with `mh_replic=40, load_mh_file` | session 2: 40 more draws per chain | MATLAB's files continued with MATLAB's random numbers: proposal (as MATLAB's history file has it, and the Cholesky factor of MATLAB's inverse Hessian), every proposal and draw, acceptance ratios, statistics over the 100 draws |
| `sw_post` | `sw_post.mod` | 2 × 40 draws, `sub_draws=30, bayesian_irf, irf=5, moments_varendo, conditional_variance_decomposition=[1 4], contemporaneous_correlation, ar=2, smoother, forecast=4`; `dy pinfobs robs` | the three random sub-samples; posterior IRFs (7 shocks), theoretical moments, `MeanForecast`, `PointForecast` (MATLAB's shocks), smoothed means |
| `sw_post1` | `sw_post1.mod` | 1 × 40 draws, `mh_drop=0.25, mh_conf_sig=0.8, bayesian_irf, relative_irf, irf_shocks=(em), irf=5, forecast=3`; `y pinf r` | default `sub_draws` = the 30 kept draws: the forecasts use them in order, the IRFs a random sub-sample |

Tolerances: those of the fs2000 cases (table "Criteria and tolerances" above). Not parity tests
(Dynare.jl's own files and random numbers): `mh_recover` after an interruption in chain 2 (chain 1
complete) and, with one chain of `MH_CHECKPOINT + 3` draws, after the file save at draw 1000;
`mh_recover` after a complete run raises MATLAB's error; 35 + 25 draws with `load_mh_file` equal one
run of 60; `load_mh_file` with `mh_replic = 0`; `tune_mh_jscale` with Dynare.jl's random numbers;
`load_mh_file` through `sw_load.mod` on MATLAB's files; `sw_post.mod` and `sw_post1.mod` run and
store results of MATLAB's shapes (these `.mod` runs use Dynare.jl's default `riccati_tol`: the
estimation command sets the likelihood options itself).

**Results** (MATLAB R2026a Update 3, Dynare 7.2 arm64, Apple M4 Mac mini, 2026-12-22; Julia 1.12,
`--check-bounds=yes --threads=4`): 153 of 153 pass.

- Tuning: MATLAB's normals and uniforms used exactly; scales and every update within 1e-12;
  largest log posterior gap 2.5e-11; chains after the tuning within 9.1e-17.
- `load_mh_file`: MATLAB's 60 draws read exactly; the 2 × 40 continued draws within 1.8e-16,
  log posteriors within 1.1e-10, acceptance ratios equal (0.3, 0.225); posterior statistics within
  6.9e-16.
- `sw_post` (30 random draws): sub-samples equal MATLAB's; IRFs within 1.5e-14, covariances within
  8.8e-12, correlations 4.8e-12, contemporaneous correlations 3.6e-12, variance decompositions
  1.1e-11, conditional variance decompositions 2.3e-14, forecasts 1.6e-13, smoothed means 2.9e-14
  (HPD bounds included: with 30 draws MATLAB's are finite).
- `sw_post1` (30 kept draws in order; IRFs on 30 random draws): IRFs (`relative_irf`) within
  1.2e-12 (HPD bounds 3.5e-13), forecasts within 1.5e-12 (HPD bounds 8.6e-13).
- Not covered on SW2007: the modified harmonic mean. With 36 parameters and these short chains
  MATLAB's value is NaN (singular covariance of the kept draws; `sw_tune_a`, whose chain never
  moves: Inf) in every case, and Dynare.jl gives the same NaN/Inf; a finite value needs chains of a
  few hundred draws (a few hundred kB more of fixtures). The fs2000 cases check it.
