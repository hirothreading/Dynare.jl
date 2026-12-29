# Parity test: the nonlinear filters, `estimation(order = 2)` and `estimation(order = 3)`

Dynare.jl against MATLAB Dynare 7.2 for `filter_algorithm` (`nlkf`, `gf`, `sis`, `apf`, `gmf`, `cpf`), `number_of_particles`, `resampling`, `resampling_threshold`,
`resampling_method`, `proposal_approximation`, `distribution_approximation`, `cpf_weights`, `nonlinear_filter_initialization`, `particle_filter_options` and `pruning`,
then for the mode search and the MCMC with these likelihoods. Test: `test_particle_filters.jl`. Where the models come from: `SOURCE.md`.

## Task notes

MATLAB files ported (Dynare 7.2, `matlab/`), in `src/nonlinear_filters/`:

- `estimation/non_linear_dsge_likelihood.m`: `likelihood.jl`; `estimation/check_particle_filter_options.m`: `options.jl`; the parts for `order > 1` of `estimation/dynare_estimation_1.m` and
  `estimation/initial_estimation_checks.m`: `likelihood.jl`, called from `src/estimation/estimation.jl`, `estimation_steps.jl` and `initial_estimation_checks.jl`.
- `nonlinear-filters/iterate_law_of_motion.m`, `measurement_equations.m` and the MEX files `local_state_space_iteration_2` and `_3` (no source in the install: the formulas of the M-file
  `missing/mex/local_state_space_iterations/local_state_space_iteration_2.m` and of `simult_.m`, checked against the MEX files): `reduced_form.jl`.
- `nonlinear-filters/`: `resample.m`, `traditional_resampling.m`, `multivariate_smooth_resampling.m`, `univariate_smooth_resampling.m`, `neff.m` (`resampling.jl`);
  `unscented_sigma_points.m`, `spherical_radial_sigma_points.m`, the Kalman steps of the filters and `gaussian_filter_bank.m`, `gaussian_mixture_filter_bank.m` (`kalman_step.jl`);
  `reduced_rank_cholesky.m`, `probability2.m`, `../estimation/qr2.m` (`linear_algebra.jl`); the six filters, `probability.m` and `gaussian_mixture_densities.m` (`filters.jl`).
- Not ported because MATLAB never runs them: `residual_resampling.m` (`resample.m` has a constant that excludes it), `importance_sampling.m`, `probability3.m` and
  `fit_gaussian_mixture` (the branch of `gaussian_mixture_filter.m` for `distribution_approximation = montecarlo`, which the filter refuses at its start), the k-order branch
  (`order > 3` stops at an undefined variable).
- The online filter (`estimation/online/`, `solve_model_for_online_filter.m`) has its own test, `../online_filter`.

Models: the NKM of `../occbin_nkm` without its constraint, with a measurement error on each observed variable, at order 2 and 3 (`nkm.inc`); Smets and Wouters (2007) with growth rates that
are not linear, at order 2 (`sw.inc`); `dsge_base2.mod` of Dynare's test suite (`dsge.inc`).

- The NKM as written has a singular covariance matrix of the states (`y = c + x`, and the three are states): MATLAB's `chol` of it succeeds or not by its rounding. `nkm_states.inc` writes
  one equation in another way, and the states are six.
- The model of Smets and Wouters is linear, and MATLAB stops at order 2 (`Unrecognized field name "ghs2"`, `linear_model` in `matlab_behaviour.txt`): `sw_growth.inc` has the exact growth rates.
- Its 20 states have a covariance matrix of rank 18 (code 201 with the default initialization, by rounding), so the cases have `nonlinear_filter_initialization = 3`; and seven shocks can't give the
  states of the next period a covariance matrix of full rank: `gf`, `gmf`, and `nlkf` and `cpf` with the unscented nodes stop in MATLAB at a Cholesky decomposition (of a matrix singular up to rounding).
  `nlkf` with the cubature runs, from square roots of singular matrices that rounding decides: MATLAB's own result moves by 7 log points when the parameters move by 1e-13. These are not
  test points. `sis`, with and without pruning, and `apf` are compared, and `cpf` with the cubature, which stops at an index out of bounds whatever the rounding.

## Fixtures

`run_matlab.sh [script]`, on the stock Dynare 7.2 files:

- `make_fixtures.m` (1 minute): the likelihood at two points for each case of `cases.txt` (`values.csv`, `points.csv`, `messages.txt`), and the MEX files and the resampling functions on given
  inputs (`kernels.mat`).
- `make_commands.m` (1 minute): the commands of `commands.txt`: mode searches (`searches.csv`, `traces.csv`), the Hessian after one, and MCMCs (`normals.csv`, `iterations.csv`, `chains.csv`);
  `command_values.csv`, `command_names.txt`.
- `make_noise.m` (2 minutes, after the two others: it reads their files): how far MATLAB's own results move when the parameters move by 1e-13 (`noise.csv`; `../measured_noise.jl`).
- `make_behaviour.m` (1 minute): what MATLAB does with the commands of `behaviour_cases.txt` (`matlab_behaviour.txt`).

MATLAB R2026a, Apple M4 Mac mini, 2026-12-29. R2026a ends these runs with a crash at exit (status 137), after the last line of the script (`<script>: done`).

**The random numbers.** While a filter runs, `rand` and `randn` are functions (`recorder/`) that round MATLAB's numbers to six decimals and record them, in order; MATLAB goes on with the rounded
numbers. Dynare.jl's filters get the same numbers (`ReplayedDraws`), and the test checks that they use them all. `draws.mat` and `command_draws.mat` hold them as integers (times 1e6), each
sequence once. MATLAB's filters start from the same seed at each evaluation (`make_commands.m` checks that the numbers are the same); the simulation of `nonlinear_filter_initialization = 2` goes on
with the global generator.

**Reproducibility.** At order 3 MATLAB's decision rules change in their last bits from one run to the next (`make_noise.m` prints `same 0` for the cases `*_order3`), so `values.csv` can differ there
in the last digits, and `traces.csv`, `searches.csv` and `command_values.csv` for `search_order3`.

## What is compared

Tolerance: `|Julia - MATLAB| <= 1e-9 max(1, |MATLAB|)` for every number, except the listed cases below.

- **At given parameters**: minus the log posterior, the code and the penalty, the log density of each period, the mean and the variance of the initial states.
- **The decision rules** and one resampling with each method, on given inputs.
- **Mode searches**: Dynare.jl's objective at every point of MATLAB's search, and Dynare.jl's optimizer, given MATLAB's values, must ask for MATLAB's points.
- **MCMC**: replayed with MATLAB's normal vectors, uniforms and filter draws.
- **MATLAB's refusals**, with its messages or clearer ones.
- **Dynare.jl alone** (not parity): the commands with its own random numbers, the same likelihood in parallel, the global generator left alone.

MATLAB's filters return no filtered means: there is nothing to compare there.

## Results

Apple M4 Mac mini, Julia 1.12, 2026-12-29: 1977 of 1977 checks with either preprocessor, with and without `--check-bounds=yes`. Minus the log posterior (relative): `nlkf` within 1.4e-12, `sis` 2.3e-11,
`apf` 2.7e-11, `gmf` 1.3e-10, `cpf` 1.7e-10, `gf` 4.3e-10. Searches: objective within 1.6e-13, points within 1.1e-16. MCMC: draws and log posteriors within 7.5e-14.

## Listed as ill conditioned (`../measured_noise.jl`)

The cases of `gf`, `gmf` and `cpf` with `cpf_weights = murrayjonesparslow` (`pf_ill_conditioned` in the test). Cause: their weights are ratios of normal densities of the states whose covariance
matrices are nearly singular (as many states as, or more states than, shocks), so that the rounding of the decision rules is multiplied by the condition number of these matrices. The entries
whose measured move is too small to be listed keep the plain tolerance. The Hessian after `search_simplex` (second differences of the likelihood) is compared in the same way, and the Laplace
approximation keeps the plain tolerance.

## `resampling_method = smooth`

`multivariate_smooth_resampling.m` sorts the particles along each eigenvector of their second moment on its own, and puts the new coordinates together by rank. The new particles
depend on the signs and the order of the eigenvectors, and MATLAB's `eig` takes its symmetric or its general solver as the computed matrix happens to be exactly symmetric or not. With parameters moved by 1e-13
MATLAB's own likelihood moves by 0.01 to 80 log points. So:

- one resampling is compared at 1e-9, at a point where MATLAB's result doesn't move (`kernels.mat`; the script checks it);
- the filters are compared statistically (`smooth.csv`): 200 seeds on each side, the means within four standard errors and the Kolmogorov-Smirnov distance below its 0.1% bound;
- **`smooth` with `pruning`** (`smooth_sis_pruning`, `sis`, 1000 particles, `dsge.inc`) passes this comparison narrowly, and the two programs probably don't have the same distribution
  there: with 200 seeds the mean is -234.09 (standard deviation 1.33) in Dynare.jl and -233.73 (1.62) in MATLAB, t = -2.45, and the Kolmogorov-Smirnov distance is 0.190, below the
  0.1% bound of the test (0.195) and above the 1% bound (0.163). On 1200 of MATLAB's own matrices, bit for bit, the LAPACK of Julia (OpenBLAS) gives other relative signs of
  the eigenvectors in 330, with every driver tried (`syev`, `syevd`, `syevr`, `geev`, `geevx`), and it is these signs that the joint distribution of the states and of the
  pruned states depends on. With `kitagawa` the same case agrees (t = -0.4, distance 0.055). The case is kept in the comparison (the lead's choice, 2026-12-29: a case is not
  left out because it may fail); if it fails on another set-up it is marked broken there, with these figures.

## MATLAB's code against its manual, and faults of Dynare met here

Reproduced (Dynare.jl warns for those marked W):

- W `resampling = generic` compares the effective number of particles with `resampling_threshold` times the number of observations, not of particles (pydynare's `DYNARE_BUGS.md` #386).
- W With it, `sis` moves the particles only when it resamples (#382).
- W `resampling_method = stratified` uses `cumprod(noise)` in the place of ordered uniform numbers: nearly all new particles are copies of the first ones (#377).
- W With one observed variable `probability2.m` sums over the nodes: the likelihood of `nlkf`, `gf` and `gmf` is not that of the model (#385).
- The covariance matrix of correlated measurement errors `H` is replaced by `L'L` (`L` its Cholesky factor, `H = LL'`) with the cubature and Monte Carlo nodes, and its factor by the square roots
  of its elements in `gf` and `gmf` (with a negative covariance MATLAB stops, `negative_correlation`; Dynare.jl reports a complex likelihood). Not in pydynare's list.
- With pruning at order 3 each of the three components of the pruned state starts at the state itself: they sum to three times its deviation. Not in pydynare's list.
- `murrayjonesparslow` with the cubature or Monte Carlo nodes factorizes a matrix of the size of the nodes, always singular: the likelihood is `-Inf` (#380).
- `gf` adds 1e-6 to each weight, so that its likelihood has a floor.
- `initial_state_prior_std` is used as a variance, and its default is 0.1 (the manual: the diagonal of the covariance, 1). `mixture_measurement_shocks` has no effect.

Errors in both, with a clearer message in Dynare.jl: order above 3 (#875), `apf` with pruning at order 3 (#877), a linear model at order 2, a shock without variance, `residual` and
`multinomial` resampling (accepted by the preprocessor), `mode_compute = 0` without mode file and with `cova_compute = 1`.

Where Dynare.jl departs: a filter that MATLAB stops with an error at a Cholesky decomposition is a rejected point during a search or an MCMC (MATLAB's command stops); at the initial values both stop. With an
error other than those of the filter at the initial values MATLAB goes on silently at order > 1; Dynare.jl stops. `smoother`, `filter_step_ahead` and `forecast` with an MCMC are refused before it, not after.
`proposal_approximation = montecarlo` without `distribution_approximation = montecarlo` in `gf`: MATLAB draws from the global generator; Dynare.jl from the filter's seed.
