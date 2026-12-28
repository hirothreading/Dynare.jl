# The slice sampler and the options of `posterior_sampler_options`: parity with MATLAB Dynare 7.2

`test_slice_sampler.jl` compares `src/estimation/slice_sampler.jl` (the port of `matlab/estimation/slice_sampler.m` and
`rotated_slice_sampler.m`), the `estimation` command with `posterior_sampling_method = 'slice'`, and the options of the random-walk
Metropolis-Hastings in `posterior_sampler_options`, with fixtures written by `make_fixtures.m` (run with `run_matlab.sh`, 55 minutes, of which 47 for the two
cases of NKM with the piecewise Kalman filter) on the stock
Dynare 7.2 files. Machine, versions and date: headers of the files. Models: `SOURCE.md`.

**The draws are MATLAB's.** The sampler calls `rand(1,1)` (and `randperm` with `mode_files`) on a stream `mt19937ar` that MATLAB seeds for each
chain (1, 3, 6, ... with the default seed 0); `MatlabTwister` gives the same numbers. MATLAB draws from priors that are not uniform with `randn`
and its toolbox (`gamrnd`, `betarnd`), which Dynare.jl can't reproduce: in the cases that need such draws the test starts from
MATLAB's starting points (`record.InitialParameters`) or replays the draws that the script recorded. The solver of the inversion filter (`csolve.m`) also
draws `randn` from the chain's stream: `nkm_ivf` replays the sampler's uniform numbers. The script runs copies of
the routines that record the random numbers without changing them (`slice_random_number.m`).

A chain only depends on the posterior through comparisons: as long as each has the same outcome on both sides, the draws agree to
rounding, whatever the small differences of the posterior.

## What is compared

1. **The sampler on analytic densities** (`replays.txt`, `slice_objective.m`), with MATLAB's random numbers: every draw, its log density, the
   number of evaluations and the messages of `slice_iter_info`. They reach the rare branches: more than 30 steps, no solution near a bound,
   a start without solution, a parameter whose slice is too narrow, a fixed parameter, `use_prior_draws`, several modes.
   The rotated sampler gets MATLAB's directions, whose signs depend on the LAPACK library; Dynare.jl's are compared up to the sign.
   Tolerance 1e-13.
2. **The command from beginning to end**, where it gives MATLAB's chains by itself (`one`, `uniform`, `bound`, `small_step`, `modes`, `nkm_pkf`,
   `nkm_pkf_fast`, `recover`; `two` and `mh_cov` from MATLAB's files with `load_mh_file`): the bounds, the starting points, every draw and its log posterior,
   the next number of each stream, the evaluations per iteration, the last `slice_iter_info`, and the statistics (mean, median, variance, HPD
   interval, the mode among the draws, the marginal density by the modified harmonic mean).
3. **The chains from MATLAB's starting points** (`two`, `bad_start`, `prior_draws`, `nkm_ivf`, `from_mode`, `hessian`, `mh_cov`): the same.
4. **The random-walk Metropolis-Hastings** with `use_mh_covariance_matrix` (`rwmh_cov`), and with the Student proposal, `scale_file` and `save_tmp_file`
   (`rwmh_student`), with MATLAB's normal and uniform numbers.
5. Not against MATLAB: Dynare.jl's files (a run interrupted and completed with `mh_recover`, or continued with `load_mh_file`, gives the draws of an
   uninterrupted run; threads don't change them), the options and their errors.

The log posterior at three starting points of Smets and Wouters (the prior mode and two draws of the prior) uses the measured-noise criterion
(`../measured_noise.jl`; `noise.csv`, written by `make_noise.m`: `run_matlab.sh make_noise`): the data are ten times too volatile for the shocks there and
MATLAB's multivariate Kalman filter is ill conditioned (its univariate filter gives Dynare.jl's value).

Tolerances: draws 1e-10 relative to the largest value of the parameter, log posterior `1e-9 * max(1, |MATLAB|)`, statistics 1e-9, marginal density
1e-8, bounds 1e-9 relative.

## Cases (`cases.txt`)

| Case | Model | What it covers |
|---|---|---|
| `one` | Smets and Wouters, 4 parameters, 80 observations | one chain from the prior mode, `mode_compute` ignored, `mh_drop` |
| `two` | the same | two chains, `initial_step_size`, then `load_mh_file` |
| `uniform` | uniform priors | three chains: the starting points are MATLAB's too |
| `bound` | `estimated_params` bounds | a start outside them, draws up to the bounds; no temporary files |
| `bad_start` | a prior centred on the indeterminacy region | the start has no posterior: a draw of the prior |
| `small_step` | 4 parameters | the interval goes to the bound after 30 steps |
| `prior_draws` | 4 parameters | `use_prior_draws`, two chains |
| `mh_cov` | 4 parameters | a Metropolis-Hastings run, then `rotated` with its covariance (`use_mh_covariance_matrix`) |
| `hessian`, `from_mode` | 4 parameters | `slice_initialize_with_mode` with a mode file, rotated and not |
| `modes` | 4 parameters | `mode_files` with three points |
| `nkm_pkf`, `nkm_pkf_fast`, `nkm_ivf` | NKM, 9 parameters, 120 observations | OccBin: the piecewise Kalman filter, also with `fast_likelihood_evaluation_for_rejection` (MATLAB's draws are the same), the inversion filter with two chains |
| `recover` | 4 parameters | MATLAB's run stopped by an error and completed with `mh_recover` |
| `rwmh_cov`, `rwmh_student` | 4 parameters | the options of the Metropolis-Hastings |

`sw_four_mode.mat`, `sw_four_modes.mat` and `sw_four_scale.mat` are inputs written by the script (a mode search with `mode_compute = 4`; that mode and
two points around it; a scale). `metropolis_two` and `metropolis_mh_cov` are MATLAB's files after the first session.

## Faults of Dynare 7.2 seen here

- `slice_sampler.m` never ends when the posterior is infinite at a bound, finite within 300 times `sqrt(eps)` of it and above the slice there
  (case `flat_edge`: stopped after 20000 evaluations). Dynare.jl ends the step there.
- `use_prior_draws` stops with an error (`best_candidate`) when the start has no posterior, the use the manual gives for it (case
  `prior_draws_bad`). Dynare.jl takes the first draw from the prior with a posterior.
