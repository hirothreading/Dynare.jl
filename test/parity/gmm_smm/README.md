# Parity test: `method_of_moments(mom_method = GMM | SMM)` and `matched_moments`

## Task notes

MATLAB Dynare 7.2 files ported (`<DYNARE_REF>/matlab/+mom/`): `run.m` (GMM and SMM), `matched_moments_block.m`, `get_data_moments.m`, `objective_function.m` (GMM and SMM
without the analytic derivatives), `optimal_weighting_matrix.m`, `mode_compute_gmm_smm.m`, `standard_errors.m` (finite differences), `Jtest.m`,
`transform_prior_to_laplace_prior.m`, `default_option_mom_values.m`, `print_info_on_estimation_settings.m`, `display_comparison_moments_irfs.m`, and
`+pruned_SS/pruned_state_space_system.m` at order 1. In Dynare.jl: `src/mom/`. The pruned state space at orders 2 and 3, the simulation, the filters and the optimizers are those
of the other commands.

## Models (`SOURCE.md`)

| `.mod` | what it covers |
| --- | --- |
| `ansch_orders` | GMM at orders 1, 2 (also `k_order_solver`) and 3, uncentered and centered moments (`prefilter`), at fixed points; duplicate lines in the block |
| `ansch_smm` | SMM at orders 1 to 3 with and without pruning, `prefilter`, the three filters, moments of order 3 and 4, at fixed points |
| `rbc_gmm` | GMM at orders 1 to 3 of a model with predetermined variables; starting values from the calibration |
| `rbc_me` | SMM with calibrated and estimated measurement errors and a correlation, missing observations, `bounded_shock_support`, a weighting matrix in a `.mat` file |
| `ansch_gmm` | order 2, two stages, csminwel |
| `ansch_prior` | the penalized estimator, one stage with the optimal matrix, a scaling factor, `first_obs` and `nobs`, newrat, `mode_check` |
| `ansch_smm_search` | SMM at order 2, two stages, newrat then csminwel |
| `sw_gmm` | Smets and Wouters (2007): 9 parameters, 22 centered second moments of 4 variables, two stages, csminwel |
| `nkm_gmm` | Dynare's NKM without its constraint, order 2: 8 parameters, 16 moments, csminwel |

The data of the last two are simulations of the models at other parameter values (`make_inputs.m`).

## Regenerate

`run_matlab.sh make_inputs` (the data), then `run_matlab.sh` (`make_fixtures.m`), `run_matlab.sh make_behaviour` (`matlab_behaviour.txt`: MATLAB's messages and results for
variations of a small model) and `run_matlab.sh make_noise` and `make_replay_noise` (`noise.csv`, `noise_replays.csv`; after `make_fixtures`, on the machine of the fixtures). Stock Dynare 7.2 (`../_common/use_stock_dynare72.m`), with two
corrections of one line each, named in the headers of the files concerned (`../_common/use_replaced_dynare72.m`):

- order 3 (`ansch_orders`, `ansch_smm`, `rbc_gmm`): stock Dynare 7.2 stops with `Unrecognized field name "verbosity"` at order 3 and with `k_order_solver`;
  the copy of `default_option_mom_values.m` sets that field (it only decides what is printed);
- `rbc_me`: `bounded_shock_support` cuts both tails of the measurement errors (stock: the lower one twice).

MATLAB R2026a may crash or hang at exit after the last line of a script: judge a run by that line and the files.

## Tolerances

- The moments of the data, the weighting matrices, the bounds, and at 7 or 8 fixed points of each variant the value of the objective, the error codes and penalties, the distance
  and the model's moments: `|Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)`. SMM gets MATLAB's normal numbers (`shocks_*.csv`) and needs no other rule.
- The full optimal weighting matrix: 1e-9 relative to the scale of each entry (`sqrt(W_ii*W_jj)`), as the Hessian of `../hessian`: it is the inverse of a matrix with a
  condition number of 1e4 to 1e6 once scaled. Not compared for `rbc_gmm` (see below); what is computed from it there, the standard errors and the J test, is.
- At MATLAB's estimates, the tolerances of `../hessian`: standard errors 1e-5 (relative) and covariance matrix 1e-5 (relative to the product of the standard errors);
  the J statistic and its p-value 1e-9.
- The searches replayed (`trace_*.csv`), stage by stage: the same points in the same order at 1e-10, the same end. The searches by csminwel alone (`ansch_gmm`, `sw_gmm`, `nkm_gmm`)
  are listed as ill conditioned, by their cause: the updates of the inverse Hessian amplify rounding errors along a search. They are compared with the measured-noise criterion;
  `make_replay_noise.m` measured the moves of MATLAB's own `csminwel1.m`, replayed on the same values with its start and initial inverse Hessian nudged by 1e-13
  (`noise_replays.csv`; the method of `../osr`).
- The end of Dynare.jl's own searches: the measured-noise criterion of `../measured_noise.jl`. All five searches are listed, by their cause: newrat and csminwel work with finite
  differences of the objective and stop when the improvement is small. `make_noise.m` measured how far MATLAB's own ends move when the parameters and the starting values are
  nudged by 1e-13. For `sw_gmm` that is a lot (the objective moves by 3.8 around 47, `csadjcost` by 0.7, half its standard error): its check at the end asserts
  little, the replay asserts the logic. Which listed quantities fail the criterion depends on the rounding of the build (the processor, the Julia
  version, and `--check-bounds`, which `Pkg.test` forces up to Julia 1.12 and not in 1.13); they are marked broken where they fail (`GS_END_BROKEN`, measured in the six
  settings): a model moment at the end of `ansch_prior` (gap 2.0e-3, bound 7.5e-4) on arm64 with bounds checking and on x86_64 under Julia 1.10 without it; the six
  quantities at the end of `ansch_gmm` on x86_64 under Julia 1.13 without bounds checking, where the search ends at an objective of 0.0266 against MATLAB's 0.0062.
- The comparison table: the same text as MATLAB's. `mode_check`: the grids and the objective at 1e-9.
- MATLAB's error messages (`matlab_behaviour.txt`): Dynare.jl's message contains MATLAB's.
- The other optimizers (2, 8, 9, 101) on the small model: not above the minimum of csminwel by more than 1e-4.

## Collinear moments

Uncentered moments of persistent variables (RBC), or of variables close to 1 (NKM), are so collinear that their long-run covariance matrix is singular up to rounding, and its
inverse, the optimal weighting matrix, is rounding noise on both sides (differences of 1e-7 to 1e-5 measured). `rbc_gmm`, `rbc_me` and `nkm_gmm` therefore use centered
moments (`prefilter = 1`) with that matrix, and the identity with uncentered ones (`*_identity`). Even centered, the 18 moments of `rbc_gmm`, a model with one shock,
have a scaled condition number of 1e7 to 1e8: gaps of 3e-10 and 1.5e-9 were measured for the two matrices, too close to 1e-9 for a check that must hold on other machines.
