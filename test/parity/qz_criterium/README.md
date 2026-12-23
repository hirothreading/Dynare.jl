# Stability radius of the first-order solver (`qz_criterium`)

MATLAB Dynare 7.2's `dyn_first_order_solver.m` orders the generalized Schur form with `mjdgges`, which
counts an eigenvalue as stable when its modulus is below `options_.qz_criterium` (default `1 + 1e-6`
in `stoch_simul`). LinearRationalExpectations passed that number to a selection function that compares
the squared modulus, so Dynare.jl's radius was `sqrt(1 + 1e-6) = 1 + 5e-7`: a root between the two was
stable for MATLAB and explosive for Dynare.jl (found 2026-12-23 while diagnosing the DSGE_mod sweep).
Fixed in the LinearRationalExpectations fork (commit `d29f3cc`: `solve!` passes the square).

Model (`qz_model.inc`): `y = rho*y(-1) + e`, `c = 0.5*c(+1) + y`, one predetermined variable with root
`rho` and one forward-looking variable with root 2. The Blanchard-Kahn conditions hold when `rho` is
counted as stable.

| case | `rho` | `qz_criterium` | MATLAB 7.2 |
| --- | --- | --- | --- |
| `qz_low` | 1 + 2.5e-7 | default | solved |
| `qz_in` | 1 + 7.5e-7 | default | solved (Dynare.jl before the fix: unstable) |
| `qz_out` | 1 + 2e-6 | default | "Blanchard & Kahn conditions are not satisfied: no stable equilibrium." |
| `qz_opt_in` | 1.0007 | 1.001 | solved (Dynare.jl before the fix: unstable) |
| `qz_opt_out` | 1.0012 | 1.001 | the same error |

Fixtures: `fixtures.csv`, written by `make_fixtures.m` (run through `run_matlab.sh`) with MATLAB R2026a and
Dynare 7.2 (arm64) on the M4 Mac mini, 2026-12-23: whether `stoch_simul` solves the model, the error
message, `oo_.dr.eigval`, `ghx`, `ghu`. No OccBin and no MCMC: the locally patched files of the install
are not reached. Tolerance of `test_qz_criterium.jl`: `|Julia - MATLAB| <= 1e-9 max(1, |MATLAB|)` for
`ghx` and `ghu`; for a case MATLAB doesn't solve, Dynare.jl must raise its instability error (the wording
differs: `UnstableSystemException`).
