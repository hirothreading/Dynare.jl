# Parity tests: fs2000 log likelihood and posterior mode (Track B, step a)

Compares Dynare.jl's linear (order 1, Kalman filter) estimation path with MATLAB Dynare 7.2
on the fs2000 model (cash-in-advance model of Schorfheide 2000, Dynare's classic `fs2000`
example). OccBin estimation will build on this path (CLAUDE.md §2, Track B).

## Files

| File | What it is |
|---|---|
| `fs2000.mod` | `test/models/fs2000/fs2000.mod` with only the `estimation` line changed (no MCMC). Both sides run this same file. |
| `fs2000_rho005.mod` | `fs2000.mod` with the prior of `rho` changed to `beta_pdf, 0.129, 0.05`, as in Dynare's own `tests/fs2000/fs2000.mod`. This posterior has a mode; `fs2000.mod`'s doesn't (see below). |
| `fs2000_data.csv` | Observations `gy_obs`, `gp_obs`. Both sides read this same file. |
| `make_data.jl` | Builds `fs2000_data.csv` from Dynare's `examples/fsdat_simul.m`. |
| `make_fixtures.m` | MATLAB Dynare 7.2 script that writes the fixtures for one model. |
| `run_matlab.sh` | Runs `make_fixtures.m` on copies in a temporary folder: `run_matlab.sh fs2000` or `run_matlab.sh fs2000_rho005`. |
| `fixtures.csv`, `fixtures_fs2000_rho005.csv` | Expected values, written by `make_fixtures.m`. Never edited by hand. |
| `test_fs2000_likelihood.jl` | The Julia parity tests for both models. |

## Data

`fs2000_data.csv` comes from `examples/fsdat_simul.m` in the Dynare source
(git.dynare.org/Dynare/dynare, commit `b7fd15a`, 2025-12-05; GPL-3, Dynare Team). It holds
simulated gross growth rates (about 1.00). The Dynare.jl model subtracts 1 in its observation
equations, so `make_data.jl` writes `value - 1`, printed with 17 significant digits. The
original Dynare.jl `test/models/fs2000/fs2000.csv` was never committed (`*.csv` is
gitignored), so it is unknown which dataset it held. (Dynare's `tests/fs2000/fsdat_simul.m`
is a different simulated sample.) `estimation(nobs=192)` uses the first 192 of 203 rows.

## MATLAB routines involved (Dynare 7.2, `matlab/`)

- `estimation/dsge_likelihood.m`: state space, `lik_init=1` initial conditions (`a = 0`,
  `Pstar` = unconditional variance from `lyapunov_solver`), then the Kalman filter.
- `kalman/likelihood/kalman_filter.m`: multivariate filter. Switches to the steady-state filter
  (`kalman_filter_ss.m`) once `max|K - K_old| < riccati_tol` (default 1e-6).
- `estimation/evaluate_likelihood.m`, `evaluate_prior.m`, `evaluate_posterior_kernel.m`:
  evaluation at a given parameter vector.
- `estimation/priordens.m` and `distributions/`: prior densities (beta, normal, inverse
  gamma type 1 with `std = inf`).
- `estimation/dynare_estimation_1.m`: posterior mode (`mode_compute = 5`, newrat, the 7.2
  default); results in `oo_.posterior.optimization.{mode, Variance, log_density}`.
- `estimation/do_parameter_initialization.m`: initial values. For this model MATLAB starts the
  optimizer at the prior mean (observed: its printed initial log posterior, 1017.2078, is the
  log likelihood plus log prior at the prior mean), as Dynare.jl does.

Dynare.jl side: `src/estimation/estimation.jl` (`loglikelihood`, `logpriordensity`,
`posterior_mode!`), KalmanFilterTools.jl `kalman_likelihood`.

## Quantities compared and tolerances

Evaluated at three parameter vectors, matched by name:
- `prior_mean`: where both optimizers start.
- `calibration`: the calibrated values in the `.mod` file (MATLAB reads them from a copy of the
  model without the `estimation` command).
- `newrat_end` (fs2000) or `mode` (fs2000_rho005): where MATLAB's mode search stopped. For
  fs2000 this is not a mode (see below) and is kept as a fixed point that stresses the evaluation
  (`rho` ≈ 4e-48). The script labels it `mode` only if the inverse Hessian there gives finite,
  positive variances.

| Quantity | Tolerance | Why |
|---|---|---|
| Prior mean of each parameter | abs 1e-12 | Closed form; checks the prior parameterization. |
| Log prior density, per parameter and total | abs 1e-10 | Closed form. |
| Steady state, all endogenous variables | rel 1e-10 | Closed-form `steady_state_model`. |
| Log likelihood, MATLAB with `riccati_tol = 0` (full filter every period, as in Dynare.jl) | abs 1e-6 (about 1e-9 relative) | Same algorithm; only floating-point and Lyapunov-solver differences. |
| Log likelihood, MATLAB default `riccati_tol = 1e-6` | recorded, not tested | MATLAB's steady-state switch is an approximation Dynare.jl doesn't make. The size of the gap is reported. |
| Posterior mode, each parameter (fs2000_rho005) | 0.01 posterior sd (from MATLAB's inverse Hessian at the mode) | Optimizers and their stopping rules differ; 0.01 sd is negligible statistically. |
| Log posterior kernel at Dynare.jl's mode vs MATLAB's (fs2000_rho005) | abs 1e-3 | A 0.01 sd shift in 9 parameters changes it by about 0.5·9·0.01² ≈ 5e-4. |

These were set before the first comparison and must not be loosened (CLAUDE.md §5). A
quantity that can't pass yet gets `@test_broken` with the reason. The two mode tolerances were
planned for fs2000 before it turned out to have no mode, and are applied unchanged to
fs2000_rho005.

## Results (2026-12-19, Apple M4, Julia 1.12.5)

fs2000: 86 of 86 checks pass. Largest differences seen: log likelihood 3e-12 (against MATLAB's
full filter), log priors 3e-13, steady state 2e-16 relative. MATLAB's default steady-state filter
switch (`riccati_tol = 1e-6`) changes its log likelihood by 1.0e-6 at the prior mean, 6e-8 at
the calibration and 0 at `newrat_end`.

Finding: Dynare.jl's inverse gamma type 1 prior with `std = inf` was wrong
(`src/distributions/distribution_parameters.jl` used θ = μ²/√π instead of μ²/π), so the prior
means of the shock standard deviations were 0.0472 and 0.0118 instead of 0.035449 and 0.008862.
Fixed in the same branch; without the fix, 11 of the 86 checks fail.

fs2000_rho005: 96 checks pass and 1 is `@test_broken`.
- Fixed parameters (86 checks), as for fs2000.
- Posterior mode with `posterior_mode!(...; transformed_parameters = false)` (BFGS on the
  posterior kernel in the original parameters, from the prior mean): every parameter within
  0.0054 posterior sd of MATLAB's newrat mode; log posterior 1216.014763 against MATLAB's
  1216.014768. Not tested but recorded: Dynare.jl's Hessian-based standard deviations are within
  0.6% of MATLAB's, except `bet` (3.9%).
- Posterior mode with the default `transformed_parameters = true` (what the `estimation` command
  runs): `@test_broken`. It maximizes a different function (next section); the largest gap is
  0.65 posterior sd (`del`) and its log posterior is 0.21 lower.

## fs2000: no posterior mode

`rho` has a `beta_pdf` prior with mean 0.129 and std 0.223, whose density goes to infinity at 0.
The log posterior is therefore unbounded as `rho → 0`. MATLAB's newrat runs into the boundary
(each iteration adds about 7.4 to the log posterior) and stops at `rho` ≈ 4e-48 with a singular
Hessian (all standard deviations NaN, Laplace log data density NaN). Dynare's own example
`schorfheide_2000.mod` warns against this prior, and most of Dynare's `tests/fs2000` models use
std 0.05 instead.

Dynare.jl stops at an interior point instead (`rho` ≈ 0.718), because `posterior_mode!`
maximizes in transformed coordinates through `TransformedLogDensity`, which adds the log-Jacobian
of the transformation; for this prior the Jacobian cancels the asymptote at 0. So Dynare.jl's
"posterior mode" is the mode of a different function than MATLAB's, for any prior, and the two
will generally differ even when the posterior mode exists.

Also found: Dynare.jl resolves `datafile=` against the current directory, not the folder of the
`.mod` file, so the test runs the model from this folder.

## Regenerating the fixtures

```
test/parity/fs2000_likelihood/run_matlab.sh fs2000           # writes fixtures.csv
test/parity/fs2000_likelihood/run_matlab.sh fs2000_rho005    # writes fixtures_fs2000_rho005.csv
```

Both need MATLAB R2026a and Dynare 7.2 (CLAUDE.md §6). Regenerating `fixtures.csv` on
2026-12-19 reproduced every value bit for bit. Fixtures recorded with: MATLAB Dynare 7.2 (`/Applications/Dynare/7.2-arm64`), MATLAB R2026a,
Apple M4. The fixture file header records the date.
