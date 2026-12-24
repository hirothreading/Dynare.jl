# Parity test: the newrat optimizer (`mode_compute=5`)

## Task notes

MATLAB Dynare 7.2 routines being ported (`<DYNARE_REF>/matlab/optimization/`): `newrat.m`,
`mr_hessian.m`, `mr_gstep.m`, `csminit1.m`, `bfgsi1.m`, `penalty_objective_function.m`; the newrat
branch of `dynare_minimize_objective.m` (its options: `options_.newrat`, `options_.gstep`,
`options_.gradient_epsilon`); `estimation/prior_bounds.m` (for `prior_trunc = 0`) and the bounds
part of `check_bounds_and_definiteness_estimation.m`; the call in `estimation/dynare_estimation_1.m`.

How newrat uses the objective: it calls `penalty_objective_function`, which returns the objective
(minus log posterior) or, where it is infeasible, the current penalty plus `info(4)`; and a vector
`[-log prior; per-period likelihood contributions]` (the fourth output of `dsge_likelihood`),
from which `mr_hessian` builds an outer-product-of-gradients Hessian. Dynare.jl therefore gets a
separate objective for newrat, not `DSGELogPosteriorDensity` (which returns -Inf on failure).

Not part of this port: the Hessian MATLAB reports after the search (`matlab/hessian.m` with
`options_.gstep`, used for the posterior variance with the default `newrat.hess = 1`); Dynare.jl
keeps its own finite-difference Hessian for that, as before. `info(4)` for infeasible points:
exact for out-of-bounds points (squared distance, codes 41/42); 0.1 otherwise (MATLAB uses other
values for some failures, e.g. Blanchard-Kahn ones); the evaluation traces show whether such
points occur.

## Fixtures (written by `make_fixtures.m`), in four layers

1. A closed-form objective (`toy_objective.m` and the same formula in Julia): newrat's building
   blocks (`csminit1`, `mr_hessian`, `mr_gstep`) and a full newrat run, without any filter. The
   full run's per-period vectors are recorded too (`trace_toy_dlik.csv`), for a replay test.
2. `fs2000_rho005` (linear Kalman filter) with `riccati_tol = -1` (MATLAB's full filter in every
   period; Dynare.jl's default is MATLAB's 1e-6 since 2026-12-22, and the test sets -1 explicitly
   for this run): a full newrat run from the prior mean. Also the run with MATLAB's
   default `riccati_tol`, which is what `estimation` does in MATLAB.
3. NKM with the OccBin PKF: a full newrat run from the prior mean.
4. NKM with the inversion filter (`NEWRAT_ONLY_IVF=1`, added 2026-12-20): newrat from the prior
   mean with `newrat.maxiter = 20` (first recorded with 2; MATLAB stops by itself after 13). The IVF objective returns no
   per-period contributions, so `mr_hessian` uses no outer-product Hessian: a branch the other
   runs don't reach.

For each newrat run, the sequence of objective evaluations (point, value, `info`) is recorded
through a copy of `penalty_objective_function.m` with one added line, written into the temporary
folder where MATLAB runs, so that the first evaluation where the two sides part can be located.

## Tolerances (set before the first comparison)

| Comparison | Criterion |
|---|---|
| Closed form: every evaluated point and value, and the end point | abs 1e-10 (same formula on both sides; only rounding differs) |
| `fs2000_rho005`, `riccati_tol = -1`: the evaluation sequence | the same number of evaluations, and every point within 1e-8 relative; if not, the first evaluation where they part is reported |
| `fs2000_rho005`: the end point | each parameter within 0.01 posterior standard deviation (MATLAB's, as in `../fs2000_likelihood`), log posterior abs 1e-6 |
| NKM (piecewise objective): the end point | log posterior abs 1e-3, each parameter within 0.01 prior standard deviation; where the evaluation sequences part is reported, not tested |

## What happened to the closed-form criteria (recorded after the first comparisons)

- The first closed-form objective used `sin`, `cos` and `exp`. Its building blocks differed from
  MATLAB's by about 1e-8: the two math libraries round those functions differently in the last
  bit, and newrat's finite differences (steps around 1e-6) amplify that. It was replaced by a
  polynomial objective (only `+`, `-`, `*`, `/` on exactly representable data, summed in a loop),
  with which the building blocks agree within 1e-10.
- Even so, MATLAB's and Julia's values of that formula differ by about 2e-14 (MATLAB may fuse
  multiply-adds on this processor), and `mr_gstep`'s second differences with a step of 1.65e-7
  amplify that into different steps from evaluation 38 of the full run. Exact agreement of a full
  run is therefore not possible when the objective is computed on both sides, and those two
  checks are `@test_broken` with that reason.
- The loop logic is tested instead by a replay: Julia's newrat receives MATLAB's recorded value and
  per-period vector for every point it asks for, and must ask for MATLAB's points in order and end
  where MATLAB ends.
- The same amplification applies to the fs2000 sequence check; the end-point criteria stand.

## Results (2026-12-19, Apple M4, Julia 1.12.5; `test_newrat.jl`, about 3.5 minutes)

- Closed form: the building blocks (`mr_hessian`, `csminit1`, `mr_gstep` at the start point)
  agree within 1e-10, and the replay of the full run asks for MATLAB's 192 points in order and
  ends where MATLAB ends (same end point, value, iterations, evaluation count, exit flag). The
  newrat logic is therefore ported as MATLAB runs it. The free run is `@test_broken` (see above).
- Parameter order: newrat loops over the parameters in order, so Dynare.jl's mode search now runs
  on the estimated parameters in MATLAB's order (shock standard deviations first; see
  `matlab_parameter_order`) and maps the result back. The bounds are MATLAB's: the prior's support
  combined with the `estimated_params` bounds, which Dynare.jl used to drop.
- `fs2000_rho005` with the full filter: the evaluation sequences are identical up to evaluation
  29 and part at evaluation 30, the first step after the first Hessian. The objectives differ by
  about 1e-11, and with finite-difference steps down to 3.6e-8 that changes the step. Dynare.jl
  then needs 1307 evaluations against MATLAB's 2246 and ends with a log posterior 9.8e-6 higher,
  which is within newrat's own stopping rule (stop when the improvement is below 1e-5); the end
  points differ by up to 0.0157 posterior sd (`del`; `bet` 0.0139, the others below 0.002).
  The pre-registered end-point criteria (0.01 posterior sd, 1e-6) are `@test_broken` with that
  reason. The path depends on the platform's rounding: on the Mac Pro (x86_64, Julia 1.13,
  2026-12-20) the run also parts at evaluation 30 but takes 2042 evaluations and ends within
  0.003 posterior sd of MATLAB's end point (log posterior 2.0e-6 higher), so the 0.01 sd
  criterion is a plain `@test` on x86_64 and stays `@test_broken` on aarch64; the 1e-6 criterion
  is broken on both. The `estimation` command's run (the same search from Dynare.jl's own prior mean, which
  differs from MATLAB's in the last bits) did end within 0.01 posterior sd of MATLAB's estimation.
- NKM with the PKF: the sequences also part at evaluation 30. On this kinked objective the two
  searches stop at different points: Dynare.jl after 4169 evaluations at a log posterior of
  1696.158423, MATLAB after 11574 at 1693.546513, up to 0.33 prior standard deviations apart.
  MATLAB confirms the objective at Dynare.jl's end point (`../occbin_nkm/fixtures_points.csv`,
  point `julia_newrat_end`). The end-point criteria are `@test_broken`.
  Since 2026-12-24 (inverse gamma hyperparameters solved as MATLAB does: the log prior moved in
  its last digits) Dynare.jl's search on the M4 stops after 1259 evaluations at 1695.486638.
- Penalties: MATLAB's traces contain out-of-bounds points (codes 41/42; same penalty in
  Dynare.jl), PKF failures (code 320, penalty 0.1 on both sides) and, for NKM, four points where
  the Blanchard-Kahn conditions fail (code 4), which MATLAB penalises with `info(2)` (about 1.01)
  and Dynare.jl did with 0.1. Those four come after the sequences have parted. Since 2026-12-20
  (branch `estimation/bk-penalty`) Dynare.jl returns MATLAB's code and `info(2)`; the test checks
  them at the four points (tolerance 1e-8, set before the comparison). A first prototype was
  4.0e-6 off: MATLAB's estimation uses `qz_criterium = 1 - 1e-6` for a stationary model
  (`select_qz_criterium_value.m`), not `1 + 1e-6`. Dynare.jl's own newrat paths never hit
  such a point, so their figures are unchanged.

- NKM with the IVF (added 2026-12-20; criteria set before the comparison: the replay asks for
  MATLAB's points within 1e-10 relative and ends where MATLAB ends; Dynare.jl's objective, error
  code and penalty at MATLAB's points within 1e-6, equal, 1e-10). First recorded for 2
  iterations: all passed (247 points within 1.7e-16), and the replay found a bug on this branch
  (newrat failed when building its result: `mr_hessian` returns no inverse Hessian there;
  MATLAB: `[]`). Recorded again for 20 iterations: MATLAB stops by itself after 13 (1779
  evaluations, exit flag 1, log posterior 1690.93). The replay asks for MATLAB's 1779 points in
  order and ends with MATLAB's iterations, evaluation count, exit flag, value and end point
  (within 1e-10), but the intermediate points drift: within 1.7e-16 for the first two iterations,
  above 1e-15 from evaluation 418, 1e-10 from 1359, up to 3.7e-8. The decisions are the same, so
  this is roundoff in the BFGS updates of the inverse Hessian; the 1e-10 criterion on the points
  is `@test_broken`. Dynare.jl's objective at MATLAB's points agrees within 2.2e-7 (codes and
  penalties equal). Dynare.jl's own run takes another path (as for the PKF): after 40 iterations
  (7505 evaluations) its log posterior is 1693.48, above MATLAB's end point, and still rising.
- Compile flags (recorded 2026-12-20): these figures are for `--check-bounds=yes`, which
  `Pkg.test()` uses. Without that flag Julia compiles the objective slightly differently, and the
  same amplification sends Dynare.jl's own newrat on another path: on fs2000_rho005, 2576
  evaluations, ending 0.0016 posterior sd from MATLAB's end point (so the 0.01 sd check passes,
  an unexpected pass of its `@test_broken`), objective 3.5e-6 from MATLAB's; on NKM, 1522
  evaluations and a log posterior of 1696.170183. Run the test as `Pkg.test()` does.

Conclusion: the optimizer is the same, but on these objectives newrat amplifies differences in
the last bits of the objective, so the two sides cannot be expected to stop at the same point.
Parity of the estimation is established through the objective itself (equal at any point, within
1e-6) and through the closed-form replay of the optimizer.

## newrat restarted on NKM with the IVF: the diagonal-Hessian step without a Hessian (added 2026-12-21)

`PYDYNARE_TRIAGE.md` #21b. When an iteration improves by less than `ftol`, newrat tries a step with the
diagonal of `hhg` (`newrat.m:221-230`). With per-period contributions `hhg` is the outer-product Hessian;
without them (the IVF objective) `mr_hessian` returns `[]` (`mr_hessian.m:312-316`), and `hhg` becomes the
inverse of newrat's BFGS matrix after each iteration that improved (`newrat.m:311-313`). So the step fails
only when the **first** iteration improves by less than `ftol`: `ihh = diag(1./diag([]))` is empty and
`csminit1.m:80` (`dx = -H0*g`) stops. The recorded IVF run from the prior mean (= the estimation command's
start: `estimated_params` has no initial values) reaches the step in its last iteration (13), with a BFGS
`hhg`, and ends normally (exit flag 1): the estimation command works there.

`NEWRAT_ONLY_IVF_RESTART=1 ./run_matlab.sh` (about 4 minutes, 2026-12-21, same machine and versions):
restart 1, newrat from the end point `x` of `fixtures_nkm_ivf.csv`, improves in its first iteration and stops
after 2 iterations (539 evaluations, exit flag 1, `fixtures_nkm_ivf_restart1.csv`, `trace_nkm_ivf_restart1.csv`);
restart 2, newrat from the end point of restart 1, improves by 3.6e-6 < `ftol` = 1e-5 in its first iteration
and stops in `csminit1` after 244 evaluations ("Incorrect dimensions for matrix multiplication", `MATLAB:innerdim`,
`fixtures_nkm_ivf_restart_errors.csv`, `fixtures_nkm_ivf_restart2.csv`, `trace_nkm_ivf_restart2.csv`). The
estimation command from that point (`nkm_ivf_restart.mod`, written by the script: `estimated_params_init` at
restart 1's end point, `mode_compute=5`) stops with the same error. Dynare.jl failed there with a `MethodError`
(`diag(nothing)`); it now stops with a message that says why and that MATLAB stops too. The test replays
both restarts (MATLAB's values at MATLAB's points).

