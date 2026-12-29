# Parity test: `analytic_standard_errors` and `analytic_jacobian` of `method_of_moments(mom_method = GMM)` at order 1

## Task notes

MATLAB Dynare 7.2 files ported (`<DYNARE_REF>/matlab/`): `+mom/objective_function.m` (the derivatives of the moments and of the objective), `+mom/standard_errors.m`,
`+mom/run.m` (`analytic_derivation_mode`), `+mom/mode_compute_gmm_smm.m`, `+mom/default_option_mom_values.m`, and `+pruned_SS/pruned_state_space_system.m` with
`compute_derivs` at order 1. In Dynare.jl: `src/mom/moments_derivatives.jl`, on the derivatives of the solution of `src/params_derivs.jl` (`../params_derivs`). Orders 2 and 3: `../mom_analytic23`.

## Models

The models, data and moments of `../gmm_smm` (origins and licences: its `SOURCE.md`), with commands of their own. Data and `.inc` files are read from there.

| `.mod` | what it covers |
| --- | --- |
| `ansch_stages` | An and Schorfheide: standard errors, a correlation and parameters; centered moments; three stages (identity, diagonal, optimal matrix); csminwel |
| `ansch_prior` | the penalized estimator, uncentered moments, one stage with the optimal matrix, a scaling factor, `first_obs` and `nobs`; csminwel |
| `sw_gmm` | Smets and Wouters (2007): 9 parameters, 22 centered moments, two stages; csminwel, 15 iterations in each |
| `nkm_gmm` | Dynare's NKM without its constraint, whose `steady_state_model` block sets the parameter `chi`; no search |
| `rbc_gmm` | an RBC with one shock at its calibration, first and centered second moments; no search |

`matlab_behaviour.txt`: variations of a small linear model. The points of `points_*.csv` are evaluated with and without `prefilter`.

## Regenerate

`run_matlab.sh` (`make_fixtures.m`), `run_matlab.sh make_behaviour` (`matlab_behaviour.txt`, `behaviour_data.csv`), then, on the machine of the fixtures,
`run_matlab.sh make_replay_noise`, `run_matlab.sh make_noise` and `run_matlab.sh make_behaviour_noise` (`noise_behaviour.csv`). Stock Dynare 7.2 (`../_common/use_stock_dynare72.m`); only a copy of `penalty_objective_function.m`
also records the evaluations. MATLAB R2026a may crash or hang at exit after the last line of a script: judge a run by that line and the files.

`oo_.mom.model_moments_params_derivs` is empty after the command (below), so `make_fixtures.m` calls `mom.objective_function` once more with the derivatives. For `nkm_gmm`
it does so with `analytic_derivation_mode = -2` too, and gives it `options_.dynatol`, which `options_mom_` lacks.

## Settings chosen after a first MATLAB run

- `ansch_stages`: centered moments. With uncentered ones and the same three stages MATLAB's search ends on a bound (`stderr e_r = 1e-8`), where the standard errors are rounding noise.
- `sw_gmm`: `optim = ('MaxIter', 15)`. Without a limit MATLAB's csminwel makes 6268 evaluations in the first stage, nearly all of them for the last 1e-3 of the value. So its
  estimates are not an optimum.
- The searches of the small model (`csminwel`, `newrat`, `solvopt_analytic`): `rho` and `stderr e` estimated, with smaller variances of `u` and `v`. With `rho` and `stderr u` and the variances of
  the other variations MATLAB's search ended with `stderr u = 7.7e-7`, at its bound 0 and without standard errors, where rounding decides. Now it ends at `rho = -0.385`,
  `stderr e = 0.694`, about 30 and 57 standard errors from the nearest bound.

## Tolerances

- The derivatives of the moments: each entry within 1e-9 of the largest derivative with respect to the same parameter (stricter than the plain rule where the derivatives are small, as in the NKM).
- The gradient of the objective: 1e-9 of the larger of 1 and the sum of the absolute values of its terms, `2 s |D|' |W d|`: at an optimum the terms cancel.
- The standard errors 1e-8 (relative), with the weighting matrix of the last stage and, at the same point, with the identity, the diagonal and the full optimal matrix and
  a matrix given by the user; the covariance matrix 1e-8 of the product of the standard errors. The value, the moments, the error codes, the J test: the plain rule, 1e-9.
- The comparison table: MATLAB's text.
- Listed as ill conditioned, by cause (the measured-noise criterion of `../measured_noise.jl`; `noise.csv`, `noise_replays.csv` and `noise_behaviour.csv`, measured by the scripts here):
  - the replays of csminwel on MATLAB's values and gradients: the updates of the inverse Hessian amplify rounding errors along a search;
  - the ends of Dynare.jl's own searches, also those of the small model by csminwel with and without `analytic_jacobian` (estimates, standard errors, `Q`, J statistic).
    MATLAB's own results move there by 3.4e-11 at most, so that the criterion gives the plain rule, 1e-9;
  - the J test of `rbc_gmm`: the moments of a model with one shock are collinear up to 1e-7, and the test needs the inverse of their covariance matrix.
- The standard errors by finite differences on both sides (small model, `numerical`): 1e-8, as the others. Both sides take the same two-sided differences (`se_tolx = 1e-5`);
  MATLAB's own results move by at most 1.4e-11 (relative) under the nudges of `make_behaviour_noise.m`; the gap measured is 4e-14.
- Not a parity tolerance: the check that the standard errors with analytic derivatives are within 1e-3 of MATLAB's by finite differences (`std_numerical`). It is a sanity check of
  the fixtures, with a bound of our own.
- Where MATLAB's analytic derivatives are wrong (below), Dynare.jl's standard errors are compared with those that MATLAB computes by finite differences, to 1e-6: the
  error of these differences (`se_tolx = 1e-5`) is up to 3e-9 where the analytic ones are right.

## MATLAB's faults met here

All measured by the scripts of this folder.

- **A calibrated correlation beside an estimated one** (`correlation_estimated`): the objective keeps the calibrated *covariance* constant
  (`check_for_calibrated_covariances.m`), the derivatives the correlation. The standard error of the estimated correlation is 0.0491 with `analytic_standard_errors`, 0.0433
  by finite differences. Dynare.jl gives 0.0433.
- **A parameter that isn't estimated, set by the `steady_state_model` block** from estimated ones (`steady_state`): `run.m` tests only whether the *estimated* parameters are changed,
  and holds the others constant in the derivatives. In the example the standard errors are 0.0292 and 0.00384, by finite differences 0.0247 and 0.00388. Dynare.jl switches to
  finite differences of the steady state and of the Jacobian (`analytic_derivation_mode = -2`), as `estimation` does, and gives the latter. In `nkm_gmm` the parameter
  `chi` doesn't move the matched moments, and the two modes agree.
- **An estimated parameter changed by the steady state** (`steady_state_estimated`): `run.m` switches to mode -2 and stops, `Unrecognized field name "dynatol"`. With `analytic_jacobian`
  alone it doesn't switch.
- **`oo_.mom.model_moments_params_derivs`**, documented as the derivatives with `analytic_standard_errors`, is empty after the command: the last call of the
  objective in `run.m` overwrites it. In Dynare.jl: `method_of_moments_results().jacobian`.
