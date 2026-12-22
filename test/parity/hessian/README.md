# Parity test: the Hessian at the posterior mode

After newrat (`mode_compute = 5`), MATLAB Dynare 7.2 computes the Hessian of minus the log
posterior kernel with `hessian.m` (`options_.newrat.hess = 1`, the default), inverts it after a
rescaling, reports the posterior standard deviations from it, and the Laplace approximation of the
log marginal data density. The inverse Hessian is also the MCMC's proposal covariance. Dynare.jl
now does the same (`src/estimation/hessian.jl`: `dynare_hessian`, `dynare_inverse_hessian`,
`laplace_approximation`), instead of FiniteDiff's Hessian.

## Task notes

MATLAB files ported (Dynare 7.2, `matlab/`): `hessian.m` (central differences, Abramowitz and
Stegun 25.3.23 and 25.3.27, step `max(|x|, sqrt(gstep(1))) * eps^(1/6) * gstep(2)`, evaluated in
the same order); the lines of `estimation/dynare_estimation_1.m` that invert the Hessian
(`inv(hh./(hsd*hsd'))./(hsd*hsd')`) and compute the Laplace approximation (`NaN` if the inverse
isn't positive definite). Not ported: the other Hessians of `dynare_estimation_1.m` (`newrat.hess`
0 and 2, `analytic_derivation`, `hessian.use_penalized_objective`), `mode_check`.

## Fixtures

`make_fixtures.m` (through `run_matlab.sh`, about 1 minute):

| Case | Point | Objective |
|---|---|---|
| `fs2000_estimation` | MATLAB's mode (its `estimation` command, newrat) | MATLAB's default (`riccati_tol = 1e-6`): the Hessian, variance and Laplace approximation the estimation command reports |
| `fs2000_full_filter` | the same | `riccati_tol = -1`: the full Kalman filter in every period (Dynare.jl's default is MATLAB's 1e-6 since 2026-12-22; the test sets -1 explicitly for this case) |
| `nkm_newrat_end` | MATLAB's newrat end point for NKM with the OccBin PKF (`../occbin_nkm/fixtures_mode.csv`) | the PKF |
| `nkm_julia_newrat_end` | Dynare.jl's newrat end point (`../occbin_nkm/points_to_evaluate.csv`) | the PKF |

## Criteria and tolerances (set before the first comparison)

Dynare.jl evaluates its own objective at MATLAB's points, in MATLAB's parameter order.

| Check | Tolerance | Why |
|---|---|---|
| Objective at the point | abs 1e-6 | The log likelihood tolerance of `../fs2000_likelihood` and `../occbin_nkm`. |
| Hessian, each entry | `abs(ΔH_ij) <= 1e-6 sqrt(abs(H_ii H_jj))` (MATLAB's diagonal) | Same formula and steps; objective differences of about 1e-11 to 1e-9 divided by `h_i h_j` (at least about 6e-8) stay far below. Against `fs2000_full_filter`; the gap to `fs2000_estimation` is reported. |
| Posterior standard deviations from the inverse | 1e-5 relative | |
| Laplace approximation | abs 1e-4 (against both fs2000 cases); `NaN` on both sides where the inverse isn't positive definite | `log det` of the inverse moves by about `n` times the Hessian's relative error. |
| The `estimation` command at Dynare.jl's own mode (fs2000_rho005): standard deviations | 1e-2 relative to MATLAB's at its mode | The modes differ by up to 0.01 posterior sd (`../newrat`). |
| The same: Laplace approximation | abs 1e-2 | |

## Results

MATLAB Dynare 7.2 with MATLAB R2026a and Dynare.jl on Julia 1.12 (`--check-bounds=yes`, as
`Pkg.test()`), M4 Mac mini, 2026-12-20. 18 of 18 checks pass.

- fs2000_rho005 at MATLAB's mode: Hessian within 6.4e-9 of MATLAB's (relative to the scale of
  each entry; the same against MATLAB's default `riccati_tol`, which doesn't change the objective
  near the mode); standard deviations within 1.6e-8 relative; Laplace approximation 1174.250996
  on both sides.
- The `estimation` command, at Dynare.jl's mode: standard deviations within 0.1% of MATLAB's at
  its mode; Laplace approximation 1174.251044 (MATLAB 1174.250996).
- NKM with the OccBin PKF: Hessian within 1e-11 at both end points. At both, the Hessian is
  indefinite (smallest eigenvalue about -1.2e6 and -1.1e6), on both sides: neither newrat end
  point is a smooth local maximum of this piecewise objective, so neither side can use the inverse
  Hessian as the MCMC's proposal covariance there. By reading the code (not run): MATLAB's
  `posterior_sampler_initialization.m` calls `chol` on it, which fails; Dynare.jl's
  `rwmh_sampler` raises an error that the covariance isn't positive definite.
