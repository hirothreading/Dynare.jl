# Parity test: `method_of_moments(mom_method = irf_matching)`

## Task notes

MATLAB Dynare 7.2 files ported (`<DYNARE_REF>/matlab/+mom/`): `run.m` (the part of IRF matching), `matched_irfs_blocks.m`,
`objective_function.m` (IRF_MATCHING, STOCH_SIMUL), `mode_compute_irf_matching.m`, `default_option_mom_values.m`,
`set_correct_bounds_for_stderr_corr.m`, `print_info_on_estimation_settings.m`, `display_comparison_moments_irfs.m`, `graph_comparison_irfs.m`.
In Dynare.jl: `src/mom/`. The optimizers, the priors, the Hessian, the Laplace approximation, the MCMC and its statistics are those of `estimation`.

## Models (`SOURCE.md`)

| `.mod` | what it covers |
| --- | --- |
| `rbc_ml` | example 1 of Dynare's `rbc_irf_matching.mod`: no priors, vectors of the workspace in the block, newrat then csminwel |
| `rbc_bayes` | its example 2 (159 IRFs, beta priors), newrat |
| `rbc_mcmc` | the same with a random-walk Metropolis-Hastings run, 2 chains of 1000 draws |
| `rbc_order2` | order 2, with and without pruning, `relative_irf`, correlated shocks, an estimated correlation; the objective only |
| `rbc_calib` | `estimated_params_init(use_calibration)`, `mode_compute = 0`, `cova_compute = 0` |
| `sw_irf` | Smets and Wouters (2007): 9 parameters, 120 IRFs, off-diagonal weights (`matched_irfs_weights`) |
| `nkm_irf` | Dynare's NKM without its constraint: 8 parameters, 72 IRFs |

The "data" of the last two are the models' own IRFs at other parameter values, computed by MATLAB (`make_inputs.m`).

## Regenerate

`run_matlab.sh make_inputs` (the `*_data.inc` files), then `run_matlab.sh` (`make_fixtures.m`) and `run_matlab.sh make_behaviour`
(`matlab_behaviour.txt`: MATLAB's messages for rejected inputs). Stock Dynare 7.2 (`../_common/use_stock_dynare72.m`); versions and machine in each header.

`run_matlab.sh make_noise` (after `make_fixtures`, on the same machine) writes `noise.csv`. MATLAB R2026a may crash at exit after the last line of a script:
judge a run by that line and the files. `rbc_mcmc` runs with MATLAB's parallel sampler switched off, so that every draw is recorded.

## Tolerances

- The matched IRFs, their positions, the weighting matrix: equal. The log determinant, the bounds and, at 8 or 9 fixed points of each model, the value of the
  objective, the error codes and penalties, the distance and the model's IRFs: `|Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)` (largest gap 1e-11).
  At order 2 with MATLAB's shocks (`normals_rbc_order2.csv`), the same (4 variants × 3 points).
- At MATLAB's mode, the tolerances of `../hessian`: the Hessian 1e-6 (relative to the scale of each entry), standard deviations 1e-5, Laplace 1e-4.
- The searches replayed (`trace_*.csv`: newrat, and csminwel for `rbc_ml`): the same points in the same order at 1e-10, the same end.
- The end of Dynare.jl's own searches: the measured-noise criterion of `../measured_noise.jl`. All four searches are listed, by their cause: newrat and csminwel
  work with finite differences of the objective and stop when the improvement is small. `make_noise.m` measured how far MATLAB's own ends move when the
  parameters and the starting values are nudged by 1e-13 (up to 1.2 for `varphip` of NKM, whose standard deviation is 13.7; 1.6e-3 for its value of the
  objective, where Dynare.jl ends 1.5e-3 lower than MATLAB). Each quantity is far within its bound (at most 0.47 of it).
- The MCMC replayed with MATLAB's normal and uniform numbers from MATLAB's mode: draws 1e-10, log posterior 1e-6, statistics 1e-9, modified harmonic mean 1e-8
  (`../mcmc`). `metropolis_covariance` is compared with MATLAB's `compute_mh_covariance_matrix.m`, not with `oo_.mom.posterior.metropolis.Variance`, whose recursion over
  the chains (GetPosteriorMeanVariance.m) leaves out the difference between their means. Dynare.jl's own draws: posterior means within 0.5 posterior standard
  deviation of MATLAB's (2 chains of 1000 draws on each side; 0.09 measured).
- The other optimizers (2, 8, 9, 101) on `rbc_ml`: not above MATLAB's minimum by more than 1e-4. MATLAB's paths are tested in their own folders.
- MATLAB's error messages (`matlab_behaviour.txt`): Dynare.jl's message contains MATLAB's.
