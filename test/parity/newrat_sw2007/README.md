# Parity test: newrat on Smets and Wouters (2007)

`test_newrat_sw2007.jl`; fixtures written by `make_fixtures.m` through `run_matlab.sh` (MATLAB
Dynare 7.2, Apple M4, MATLAB R2026a; about 4 minutes, most of it the full search).

## Why not the end point

The default set-up of Smets and Wouters (2007) has two local posterior modes, and which one a free
newrat run reaches is a path accident, in MATLAB too (`PORTING_STATUS.md`, "newrat on Smets and
Wouters (2007)"): objective differences of 1e-10 between the two programs become different steps
at the first Newton step. The free end point is therefore not compared. The three checks below
test what holds.

## Set-up

`../sw2007/sw2007_default.mod` (lik_init = 1, no presample), MATLAB's full Kalman filter in every
period (`riccati_tol = -1`; Dynare.jl's default is MATLAB's 1e-6 since 2026-12-22, and the test sets
-1 explicitly), newrat called as `dynare_minimize_objective.m` calls it
for `mode_compute = 5`, from the initial values of `estimated_params` (`set_prior`'s `xparam1`),
within the bounds estimation uses. Every evaluation newrat makes through
`penalty_objective_function` is recorded by a copy of that file with one added line, in the
temporary folder where MATLAB runs.

## Fixtures

| File | Content |
|---|---|
| `fixtures.csv` | per run (`full`, `replay`, `restart`, `hessian`): start, bounds, end point, value, iterations, evaluations, exit flag; hessian.m's Hessian at the full search's end point, the posterior variance and the Laplace approximation (dynare_estimation_1.m's lines) |
| `trace_full_thinned.csv` | the full search (85 iterations, 17,213 evaluations; MATLAB ends at minus log posterior 1527.6583): every 40th evaluation, the last one, and every one with a non-zero error code (46), 478 rows |
| `trace_replay.csv` | every evaluation of newrat with `maxiter = 2` (689) |
| `replay_dlik.f64` | for the replay's 306 evaluations made inside `mr_hessian` (the only ones whose per-period vector newrat uses, for its outer-product Hessian): `[evaluation; -log prior; per-period contributions]`, one column each (232 × 306), float64, little endian, NaN-padded where the vector is empty; binary to keep the fixtures small (`.f64`, as `.gitignore` ignores `*.bin`) |
| `parameter_names.csv` | the estimated parameters in MATLAB's order |

## Checks and tolerances (set before the first comparison)

1. Objective parity on the thinned trace: Dynare.jl's `newrat_objective` at each point gives
   MATLAB's error code; feasible points within `1e-9 * max(1, |value|)`; infeasible ones (MATLAB's
   trace holds the penalty base plus `info(4)`) the same penalty within the same tolerance.
2. Replay: Dynare.jl's newrat gets MATLAB's value, error code, penalty and (inside `mr_hessian`)
   per-period vector for each point it asks for, and must ask for MATLAB's 689 points in order,
   each within 1e-10 relative (the criterion of `../newrat`'s replays), and end with MATLAB's
   iterations, evaluation count, exit flag and value (exactly), and end point (1e-10 relative).
3. Restart at MATLAB's end point: newrat.m goes on while an iteration improves the objective by at
   least `tolerance.f` (1e-5) and stops after the first one that doesn't (newrat.m line 246, exit
   flag 1). MATLAB's own restart makes 2 iterations improving it by 1.49e-5. Dynare.jl's restart
   must stop by that rule, after as many iterations, with an improvement of at most `tolerance.f`
   per iteration. Then, at MATLAB's end point, the objective within 1e-6, and hessian.m's Hessian,
   the posterior standard deviations and the Laplace approximation with the tolerances of
   `../hessian` (Hessian 1e-6 relative to `sqrt(|H_ii H_jj|)`, standard deviations 1e-5 relative,
   Laplace 1e-4 absolute).

## Results (2026-12-21, Apple M4, Julia 1.12.5, `--check-bounds=yes`; about 15 seconds)

1. 478 points (46 infeasible: error codes and penalties equal): largest relative gap 1.3e-13
   (evaluation 81).
2. All 689 points requested, within 1.0e-13 relative (not bit-identical); iterations, evaluations,
   exit flag and value exactly MATLAB's.
3. Dynare.jl's restart: 2 iterations (MATLAB 2), 460 evaluations (MATLAB 442), improvement 1.65e-5
   (MATLAB 1.49e-5); the two restarts end at most 5.6e-4 posterior standard deviations apart.
   Hessian gap 7.6e-7, standard deviations within 5.3e-7, Laplace approximation −1614.312675 as
   MATLAB's.

Without `--check-bounds` the same 24 checks pass (restart: 466 evaluations, improvement 1.64e-5;
Hessian gap 7.7e-7).
