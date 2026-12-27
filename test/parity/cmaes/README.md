# Parity test: CMA-ES (`mode_compute = 9`, `opt_algo = 9`)

`src/estimation/cmaes.jl` against MATLAB Dynare 7.2's `matlab/optimization/cmaes.m`, called as the case 9 of
`matlab/optimization/dynare_minimize_objective.m` calls it (its initial standard deviations, options and exit flag). The function only: `osr`
with `opt_algo = 9` and `estimation` with `mode_compute = 9` are in `../cmaes_commands`.

## Files

| File | Content |
|---|---|
| `cases.txt`, `cmaes_objective.m` | the cases with an analytic objective (1 to 8 parameters), and the objectives (the same formulas in `test_cmaes.jl`) |
| `osr_cases.txt`, `osr_example.mod` | `osr` with `opt_algo = 9` and bounds; the model is the one of `../osr` (see its `SOURCE.md`) |
| `make_fixtures.m`, `cmaes_log.m` | the MATLAB script (`run_matlab.sh`, a minute) |
| `fixtures.csv`, `info.csv`, `generations.csv`, `draws.csv` | its output: results and options; stop flags and warnings; the state at the end of each generation; the draws |
| `make_noise.m`, `cmaes_nudge.m`, `cmaes_replay.m`, `noise.csv` | how far MATLAB's own searches move (`run_matlab.sh make_noise`, after `make_fixtures`) |

`make_fixtures.m` runs every analytic case twice from the same state of the generator, with the installed `cmaes.m` and with a copy that has added
lines storing values, and stops if the two differ in a bit. It also stops if the draws of `randn(N,1)` that it recorded, after a `rand(10,1)`, don't account for the
state of the generator at the end: `draws.csv` has all of MATLAB's draws.

## The draws

A new point is `xmean + sigma*B*D*z`, with `z` standard normal, `B` the eigenvectors and `D` the square roots of the eigenvalues of the covariance matrix `C`. The sign of an
eigenvector, and the basis of a repeated eigenvalue (after the first generation of a search with equal initial deviations and more parameters than
parents + 1), depend on the LAPACK library. The same `z` would then give another point. `B*z` has no such freedom, and `cmaes.m` uses `z` and `B` only through
`B*D*z`, `B*mean(z)` and a test on the length of `B*D`'s columns. So the fixtures hold `B*z`, and the test's source of draws
(`Dynare.cmaes_draw!(z, replay, B)`) returns `B'*(B*z)` with Julia's `B`. MATLAB itself shows it: with its `z` kept and its start nudged by 1e-13,
`quadratic_6_free` and `quadratic_8` take another path; with `B*z` kept they don't move.

## What is compared

At each generation: the numbers of evaluations and of NaN values, `sigma`, the best value with and without the penalty of the bounds, the best value so far, the mean, the
variances (the diagonal of `C`) and the weights of the bounds. At the end: the point, its value, the numbers of generations and evaluations, the exit flag, the
stop flags, and that all of MATLAB's draws were used and no other. Also the options and the initial deviations, the warnings, and that the
objective is never called outside the bounds.

Tolerance: `|Julia - MATLAB| <= 1e-9 max(1, |MATLAB|)`; counts, flags and messages are equal.

**Ill-conditioned cases** (`CMAES_ILL_CONDITIONED`, by cause, in `test_cmaes.jl`) use the measured-noise criterion (`../measured_noise.jl`), entry by entry, with the
moves of `noise.csv`: MATLAB's search on the same `B*z` with the start (`osr`: all the parameters of the model) nudged by 1e-13. In
`osr_one_param` the whole path agrees to 1e-14 and only the returned point is ill conditioned: several last points have the same loss up to rounding. Two points on its use here:
- the numbers of generations and evaluations of these cases are compared with it too (MATLAB's own move by 4 or 5 generations in `scales_wide` and
  `ellipsoid_extreme`);
- the generations after the end of the shortest perturbed run have no measured move and are not compared (the test prints how many, and requires at least
  80 % of MATLAB's generations).

The stop flags `warnequalfunvalhist` and `bug` are ported but no case reaches them.
