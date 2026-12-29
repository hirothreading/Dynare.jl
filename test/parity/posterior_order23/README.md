# Parity test: the posterior analyses of `estimation(order = 2)` and `estimation(order = 3)`

Dynare.jl against MATLAB Dynare 7.2 for `bayesian_irf` and `moments_varendo` after an MCMC with a nonlinear filter, and what MATLAB does there with the other options of the
posterior analyses. The filters, the mode search and the MCMC itself: `../particle_filters`. Test: `test_posterior_order23.jl`.

## Task notes

MATLAB files ported (Dynare 7.2, `matlab/`), in `src/estimation/posterior_analysis.jl` and `posterior_analysis_nonlinear.jl`: the parts for `order > 1` of
`estimation/PosteriorIRF_core1.m`, `moments/compute_moments_varendo.m`, `estimation/posterior_analysis.m` (`select_posterior_draws`), `estimation/dsge_simulated_theoretical_covariance.m` and
`estimation/dynare_estimation_1.m`. `stochastic_solver/irf.m`, `simult_.m` and `+pruned_SS/pruned_state_space_system.m` were ported with `stoch_simul`, and are used here as they are.

What MATLAB does at order 2 and 3:

| Option | Behaviour |
| --- | --- |
| `bayesian_irf` | generalised impulse responses at the order of the estimation, pruned with the option `pruning` of `estimation` (not that of the filter): 50 pairs of simulations, 100 periods dropped (`options_.replic`, `options_.drop`, not options of `estimation`) |
| `relative_irf` | the response to a shock of 0.01, not multiplied by 100 (as the manual says for `stoch_simul`) |
| `moments_varendo` | with `pruning`: covariances and autocorrelations of the pruned state space; without: a message, and no moments |
| `contemporaneous_correlation` | from the covariances, as at order 1 |
| variance decompositions, `conditional_variance_decomposition` | a message: at order 1 only |
| `smoother`, `filtered_vars`, `filter_step_ahead`, `forecast` | an error after the MCMC, unless `sub_draws = 0` (Dynare.jl: the same error, before the MCMC) |
| `filter_covariance`, `smoothed_state_uncertainty`, `smoother_redux` | no effect (Dynare.jl says so) |
| `sub_draws`, `mh_conf_sig`, `posterior_nograph`, `load_mh_file`, the marginal density, the statistics of the parameters | as at order 1 |

Models (`../particle_filters`: see its `SOURCE.md`): the NKM without its constraint at order 2 and 3, Smets and Wouters (2007) with growth rates that are not linear at order 2, `dsge_base2.mod`
of Dynare's test suite at order 3; for MATLAB's behaviour also the small model there and `unit_root.inc`, written for this test.

## Fixtures

`run_matlab.sh [script]`, on the stock Dynare 7.2 files. MATLAB R2025b, 2013 Mac Pro (x86_64), 2026-12-29.

- `make_fixtures.m` (5 minutes): the cases of `cases.txt` (`<case>.csv`, `<case>.f64`, `irf_draws.mat`), `posterior_moments.csv` and `metropolis_nkm2_pruning/`.
- `make_noise.m` (3 minutes, after `make_fixtures.m`: it reads its files): how far MATLAB's own responses move when the parameters move by 1e-13 (`noise.csv`; `../measured_noise.jl`), for the
  cases with `relative_irf`.
- `make_behaviour.m` (4 minutes): what MATLAB does with the commands of `behaviour_cases.txt` (`matlab_behaviour.txt`).

R2025b can end these runs with a segmentation violation at exit (status 137), after the last line of the script (`<script>: done`).

**The draws.** The chains are MATLAB's, short, and the test gives them to Dynare.jl's functions with the uniform numbers of MATLAB's choice of the sub-draws and the normal numbers of its
simulations, which `make_fixtures.m` rounds to six decimals and records (MATLAB goes on with the rounded numbers). One case, `nkm2`, has MATLAB's 50 pairs of simulations and 100 dropped periods;
the others have fewer (`options_.replic`, `options_.drop`), to keep `irf_draws.mat` small.

**Reproducibility.** At order 3 the decision rules of MATLAB's multi-threaded MEX files can change in their last bits from one run to the next, so the fixtures of `nkm3*` and `dsge3_pruning`
can differ there in the last digits.

## What is compared

Tolerance: `|Julia - MATLAB| <= 1e-9 scale`. The responses and covariances of the NKM are far below 1 (and their variances over the draws below 1e-10), so that `max(1, |MATLAB|)` would test nothing.
The scale of a statistic of a response is its largest value over the periods; of a covariance the product of the two standard deviations; of a correlation 1; of the statistics of the parameters the
largest of MATLAB's vector. The variance over the draws of a response or covariance has the square of the scale of that quantity (a relative error e in the draws moves the variance by up to that
square times e, however small the variance), that of a correlation the largest of the case.

- **On MATLAB's draws**: the choice of the sub-draws (exactly); mean, median, variance, HPD interval and deciles of every response and of every covariance, correlation and autocorrelation (the test
  counts that all the fields of MATLAB's structure are compared); the posterior mean and, where it is finite, the marginal density.
- **Explosive simulations** (`explosive2`, no pruning): zeros in both.
- **`posterior_moments.m`** on samples with `NaN` and `Inf`.
- **The commands** of `behaviour_cases.txt`: the same errors, the same outputs present or absent, as many graphs. Those with `pruning` need a 7.x preprocessor: the pinned one doesn't
  know this option of `estimation`, and the test checks its error.
- **Dynare.jl alone** (not parity): the command with `load_mh_file` on MATLAB's files and Dynare.jl's own random numbers.

## Listed as ill conditioned (`../measured_noise.jl`)

The responses of every case with `relative_irf`. Cause: at order > 1 the shock is then 0.01, the hundredth of a standard deviation in the NKM, and `irf.m` gives the response as the difference of two
simulations of the levels: responses of 1e-7 to 1e-5 from levels near 1, of which rounding leaves 9 digits or fewer. The second term of the criterion is the plain tolerance above. The moments
of these cases keep the plain tolerance.

**`nkm3`** (order 3, no pruning, `relative_irf`) fails the criterion for the mean, the median and the deciles, and is marked broken: gaps of 3e-15 where MATLAB's results move by less than 2.2e-16. Cause:
`simult_!` (`src/stoch_simul.jl`) keeps the simulated variables in levels and subtracts the steady state in every period, so that the rounding of the levels enters the states. With the recursion
in deviations from the steady state the gaps are at most 7.4e-17 and the criterion holds (tried, 2026-12-29): so, it seems, does the MEX file `k_order_simul` (its source is not in the install). At
order 2 `simult_.m` itself works in levels.

## Faults of Dynare met here

- Without pruning, the simulations of an explosive approximation give `NaN` responses, whose range is not above 1e-12: `PosteriorIRF_core1.m` leaves zeros in their place, without a message,
  and they count in the posterior statistics. Same numbers in Dynare.jl, with a warning. Not in pydynare's list.
- With filters of the theoretical moments (`hp_filter`, ... set by an earlier `stoch_simul`) `compute_moments_varendo.m` prints "Skipping computations" at order > 1 but goes on: there is no `return`. These
  options don't reach `estimation` in Dynare.jl. (Read in the code, not run.)
- One state variable with a unit root (`nonlinear_filter_initialization = 3`): `lyapunov_symm.m` solves the scalar equation without looking for a unit root, and the moments are `NaN`; with more states
  MATLAB stops with an error. Dynare.jl stops in both cases.
- pydynare's `DYNARE_BUGS.md` on these files: #95, #96 and #971 need more draws than one file of 100 MB or `MaxNumberOfBytes` holds, #984 a second estimation within the same second. They come
  from MATLAB's files, which Dynare.jl doesn't have. #97 is about the decompositions, at order 1 only.
