# Parity test: the online filter, `estimation(posterior_sampling_method = 'online')`

Dynare.jl against MATLAB Dynare 7.2 for Liu and West's (2001) auxiliary particle filter over the states and the parameters, at order 1, 2 and 3: the options `particles`, `liu_west_delta`,
`liu_west_max_resampling_tries` and `second_resampling` of `posterior_sampler_options`, `nonlinear_filter_initialization`, `resampling_threshold`, `pruning` and `initial_state_prior_std`
(`particle_filter_options`), and the posterior statistics that follow. Test: `test_online_filter.jl`. Where the models come from: `SOURCE.md`.

## Task notes

MATLAB files ported (Dynare 7.2, `matlab/`), in `src/nonlinear_filters/online.jl`: `estimation/online/online_auxiliary_filter.m`, `nonlinear-filters/solve_model_for_online_filter.m`,
`estimation/resampler/kitagawa.m` (`resample_indices!` of `resampling.jl`), the case `online` of `estimation/check_posterior_sampler_options.m`, and what `estimation/dynare_estimation_1.m`,
`GetPosteriorParametersStatistics.m`, `PlotPosteriorDistributions.m`, `GetPosteriorMeanVariance.m`, `GetAllPosteriorDraws.m` and `set_number_of_subdraws.m` do with this sampler. `isonline.m`: the
type `OnlineOptions`.

Models: the NKM of `../particle_filters` with larger measurement errors (`nkm_online.inc`), Smets and Wouters (2007) with growth rates that are not linear, and the linear model at order 1
(`sw_online.inc`), and the model of Dynare's own test of this filter, `tests/particle/dsge_base_Liu_West.mod` (order 3, 100 particles, 50 observations), with narrower priors (`dsge_online.inc`).

- With the measurement errors of `../particle_filters` one or two of the few particles of this test get nearly all the weight after one observation, and the variance of the kernel is a
  singular matrix up to rounding: MATLAB stops, or not, at its Cholesky decomposition. These are not test points.
- With the priors of `dsge_base_Liu_West.mod` as it is (`liu_west.inc`: `alp` up to 0.99, `tau` up to 100) the residuals of the steady state are differences of numbers up to 1e100 and more, and rounding decides
  whether MATLAB keeps a draw of the parameters: the outcome of 44 of 150 draws changes in MATLAB when the parameters move by 1e-13. So the file itself is only run on both sides (`liu_west_original` in `behaviour_cases.txt`), and the particles are compared with the priors of
  `dsge_online.inc`, where no draw changes (`edges.csv`; the test checks it).

## Fixtures

`run_matlab.sh [script]`, on the stock Dynare 7.2 files:

- `make_fixtures.m` (15 to 35 minutes on a loaded machine): the runs of `cases.txt` (`clouds.mat`, `values.csv`, `names.txt`), 40 seeds of one of them (`seeds.csv`), and the draws from the prior that rounding decides
  (`edges.csv`).
- `make_behaviour.m` (10 to 15 minutes): what MATLAB does with the commands of `behaviour_cases.txt` (`matlab_behaviour.txt`).

MATLAB R2025b, 2013 Mac Pro (x86_64, `MACI64`), 2026-12-29. R2025b ends some of these runs with a crash at exit (status 137), after the last line of the script (`<script>: done`).

**The random numbers.** The filter is Dynare's file with calls of `online_recorder.m` added at seven places (`online_lib.m`; the script stops if one of the lines is not found). While it runs, `rand` and
`randn` are the functions of `../particle_filters/recorder`, which round MATLAB's numbers to six decimals and record them, in order; MATLAB goes on with the rounded numbers. A draw from the prior is
recorded as a vector of parameters, not rounded. Dynare.jl's filter gets the same numbers (`OnlineReplay`), and the test checks that it uses them all.

**Reproducibility.** At order 3 MATLAB's decision rules (`k_order_perturbation`, several threads) can change in their last bits from one run to the next: `nkm_order3`, `nkm_order3_pruning` and `liu_west`
in `clouds.mat` and `values.csv`.

## What is compared

Tolerance: `|Julia - MATLAB| <= 1e-9 max(1, |MATLAB|)` for every number. No point is listed as ill conditioned.

- **The clouds**: after each observation the parameters, the states and the weight of each particle, the weights of the first stage, the number of tries of each particle (equal), and whether the
  variance of the kernel is still updated (equal).
- **The trajectories**: mean, median, standard deviation and 95% interval of each parameter after each observation (MATLAB prints and draws them).
- **What is stored**: the final particles, the posterior mean, median, variance, standard deviation, HPD interval and deciles, the density (two cases), the mean and the covariance matrix of the
  particles, and at order 1 the classical smoother at the posterior mean and its forecast.
- **Options without effect**: MATLAB's own clouds are the same with another `resampling_method` and `resampling`, and at order 3 with `pruning`.
- **MATLAB's refusals**, with its messages or clearer ones, and the commands that it runs.
- **Dynare.jl's own random numbers** (not parity): the same results for any number of threads, the global generator left alone, the files and the graphs; and a statistical comparison, 40 seeds on
  each side of `nkm_order1` (60 particles, 8 observations): the mean and the standard deviation of each parameter after the last observation, their averages within four standard errors and the
  Kolmogorov-Smirnov distance below its 0.1% bound (0.436).

## Results

2013 Mac Pro, Julia 1.13, 2026-12-29: 628 of 628 checks with either preprocessor, with and without `--check-bounds=yes`. Largest gaps over the 22 cases: parameters 4.4e-14, states 7.4e-13, weights 5.1e-13,
weights of the first stage 6.5e-13, trajectories 9.7e-14, posterior statistics 1.2e-14, densities 8.5e-14, classical smoother 4.5e-12, forecast 1.9e-15. In the statistical comparison the largest
|t| is 1.8 and the largest Kolmogorov-Smirnov distance 0.275.

## MATLAB's code against its manual, and faults of Dynare met here

Reproduced:

- The density of the first stage is that of a Student distribution with three degrees of freedom at `z^2`, where `z` is already the squared distance `e'H^-1 e`. Not in pydynare's `DYNARE_BUGS.md`.
- The variance of the kernel is no longer updated once the effective number of particles is below `resampling_threshold` times the number of observations, not of particles (#367).
- With pruning at order 2 the first-order states are never moved (#378); at order 3 pruning has no effect.
- A particle that finds a solution with its last try stops the filter all the same, so that `liu_west_max_resampling_tries = 1` always stops. Not in pydynare's list.
- `resampling`, `resampling_method` and `number_of_particles` have no effect on this filter: Kitagawa's resampling at each period, `particles` particles. (They change the filter that computes the likelihood at
  the initial values, which MATLAB runs first at order > 1.)
- `liu_west_delta` of `particle_filter_options`, the only place where the manual has it, is checked and never read: the filter reads that of `posterior_sampler_options`, whose options for this sampler the
  manual doesn't list. Dynare.jl warns.

Where Dynare.jl departs:

- MATLAB's graph of the parameters has `ceil(sqrt(n))` x `floor(sqrt(n))` panels for `n` parameters: with 3, 7, 8, 13, 14, 15, ... it stops there ("Index exceeds number of subplots."), after the filter and
  before the posterior statistics (`nkm_order1_errors`, `dsge_one`). Dynare.jl's has a column more. Not in pydynare's list.
- The graph is not drawn with `nograph` (MATLAB draws it: #1002). No TeX file.
- `smoother`, `filter_step_ahead`, `forecast`, `bayesian_irf` and `moments_varendo` are errors before the filter runs, unless `sub_draws = 0`; MATLAB stops at them after it (`GetAllPosteriorDraws.m`
  compares the text `'all'` with a number, `get_posterior_subsample.m` has no case for this sampler). Not in pydynare's list.
- Values of the options with which MATLAB stops in the filter (`liu_west_delta` below 1/3, where the centres of the kernels leave the bounds of the priors, or 1 and more; one try; `second_resampling` with a number of particles that is not a multiple of 40) are errors at the start.
- The statistics are always those of this run; MATLAB shows those of an earlier estimation for the standard deviations if `oo_` has them (#372).
- OccBin constraints, `loglinear`, `heteroskedastic_filter`, `endogenous_prior`, `dsge_var`, observation trends: errors; MATLAB's filter ignores them.
- With its own random numbers Dynare.jl gives each particle its own generator, so that the results don't depend on the number of threads.
