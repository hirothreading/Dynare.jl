# The samplers hssmc, dsmh and dime_mcmc: parity with MATLAB Dynare 7.2

`test_smc_samplers.jl` compares `src/estimation/smc_samplers.jl`, `hssmc.jl`, `dsmh.jl` and `dime.jl` (the ports of `matlab/estimation/smc/`) and the `estimation` command with
`posterior_sampling_method = 'hssmc'`, `'dsmh'` and `'dime_mcmc'` with fixtures written by `make_fixtures.m` (run with `run_matlab.sh`, about 25 minutes) on the stock Dynare 7.2 files. Machine,
versions and date: headers of `info.csv` and `statistics.csv`, which are written with the `.mat` files. Models: `SOURCE.md`.

**The random numbers are MATLAB's.** The script runs copies of `hssmc.m`, `dsmh.m`, `dime.m` and `rand_multivariate_student.m` that record MATLAB's own `rand`, `randn` and `randi`
(`smc_record.m`), called in the same order as in the originals; in `hssmc.m` the loop over the particles is a `for` in the place of the `parfor`. The test starts from MATLAB's draws of the
prior and gives the samplers these numbers. Where all the priors are uniform the draws of the prior are MATLAB's too, from Dynare.jl's own streams.

The kernel is evaluated with `kalman_algo = 2` with Smets and Wouters: at draws of the prior the data are far too volatile for the shocks, and MATLAB's multivariate filter is ill
conditioned there (`../slice_sampler/README.md`).

## What is compared

1. **The samplers, number for number** (`cases.txt`): the log prior and log likelihood of the initial particles; after each stage (or iteration) the particles, their tempered kernel and log
   likelihood and the weights (`hssmc`: the particles at the stages `stages` only, to keep the files small); the tempering schedule, the effective sample size, the acceptance rate, the scale, the
   stages with resampling, the number of scales `dsmh` tries; the log marginal density; the posterior mean, median, variance and HPD interval; the mode and `oo_.lprob` of `dime_mcmc`. Tolerance
   `1e-9 * max(1, |MATLAB|)`, particles 1e-9 relative to the largest value of each parameter, acceptance rates and resampling exactly.
2. **What follows the sampler** (`hs_post`): the posterior IRFs and moments, the smoother and the forecast at the particles that MATLAB chose (a copy of `get_posterior_subsample.m` keeps them), then the
   classical smoother and its forecast at the posterior mean. MATLAB erases the results of the posterior smoother when it runs the classical one (`store_smoother_results.m`): a copy of
   `save_display_classical_smoother_results.m` keeps them.
3. **Independent runs** (`statistics.txt`): ten runs of each sampler in MATLAB (seeds 1000 to 10000, see that file) and five in Dynare.jl with its own random numbers, Smets and Wouters with four parameters:
   Welch's test of equal means for each parameter and the log marginal density, |t| <= 5 (14 comparisons, 4 to 13 degrees of freedom). The samplers are small (150 particles for `hssmc`), so the runs
   differ much from each other: this checks Dynare.jl's own random numbers and draws of the prior; the algorithm is checked by 1.
4. **Refusals and limit cases** (`behaviour.txt`): MATLAB's messages in `info.csv`.
5. Not against MATLAB: the draws don't depend on the number of threads; options and their errors.

## Cases

| Case | Model | What it covers |
|---|---|---|
| `hs_four`, `ds_four`, `dm_four` | Smets and Wouters, 4 parameters, 80 observations | the default options but the size; `dm_four`: `prior_trunc` reset to 0 |
| `hs_options`, `ds_options`, `dm_options` | the same, uniform priors | every option, an unknown one, `mh_conf_sig`; `mode_compute`, `mh_replic` and `mh_drop` without effect |
| `hs_trunc` | 4 parameters | `prior_trunc` |
| `hs_full`, `dm_full` | 36 parameters | |
| `hs_nkm`, `ds_nkm`, `dm_nkm` | NKM without its constraint, 9 parameters, 60 observations | `dm_nkm`: `nodiagnostic` |
| `hs_pkf`, `dm_pkf`, `ds_ivf` | NKM with the piecewise Kalman filter (narrower priors: `nkm_pkf.mod`), or the inversion filter, observations 36 to 51 (the constraint binds from 41) | OccBin |
| `hs_post` | 4 parameters | `smoother`, `forecast`, `bayesian_irf`, `moments_varendo`, `sub_draws` |

`ds_options` has 10 stages and not fewer on purpose: with a last step of the tempering such that `step * log likelihood` is below about -708, `exp` gives MATLAB denormal numbers with few digits
(with 7 stages the particles agreed to 1e-8 only), and below -745 zeros: `hssmc.m` then stops in `chol` (`overflow`) and `dsmh.m` never ends. Dynare.jl takes the largest increment out first.
An acceptance or a resampling that rounding could decide is improbable: the values that decide them agree to 1e-9 or better, and there are fewer than 20000 of them.

With the wide priors of `NKM_common.inc` the log likelihoods of the piecewise Kalman filter of MATLAB and Dynare.jl differ by up to 4e-8 (relative) at a few draws in the tails of the prior: `nkm_pkf.mod` has narrower ones. The cause is rounding in both programs (`../occbin_pkf_tails/README.md`).
With `dime_mcmc` MATLAB can't run the inversion filter (`dime_ivf`: `dime.m` gives the objective an argument that `IVF_posterior.m` doesn't have).
