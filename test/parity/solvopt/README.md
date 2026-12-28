# SolvOpt (`opt_algo = 101`, `mode_compute = 101`): parity with MATLAB Dynare 7.2

`test_solvopt.jl` compares `src/estimation/solvopt.jl` (the port of `matlab/optimization/solvopt.m` and `apprgrdn.m`), `osr` with
`opt_algo = 101` and `estimation` with `mode_compute = 101` with fixtures written by `make_fixtures.m` (run with `run_matlab.sh`, about
two minutes) on the stock Dynare 7.2 files. Machine, versions and date: headers of the files. Models: `SOURCE.md`. For `osr` and
`estimation` the script runs a copy of `dynare_minimize_objective.m` whose call of the routine records every evaluation
(`solvopt_recorder.m`); the routine itself is Dynare's.

## What is compared

1. **The routine** (`replays.txt`: analytic objectives of `solvopt_objective.m`, only `+ - * /`, `floor` and comparisons). With MATLAB's value at
   each point that the routine asks for: every point in order, the end, its value, the numbers of iterations and evaluations, the exit flag, the
   message, and what the routine prints in the cases with the flag `o`; tolerance `1e-12 * max(1, |MATLAB|)`. Then with Julia's own values: the end.
2. **`osr`** (`cases.txt`): MATLAB's searches with MATLAB's values (as in 1); the objective, the error code and the penalty at all of MATLAB's
   points; the command from beginning to end, all its results. MATLAB's errors.
3. **`estimation`** (`est_cases.txt`): the same, and what follows the search: the Hessian with hessian.m (1e-6 relative to `sqrt(|H_ii H_jj|)`,
   as `../hessian`), the standard deviations (1e-5 relative) and the Laplace approximation (1e-4).

Tolerance where nothing else is said: `1e-9 * max(1, |MATLAB|)`.

**Every search on its own values is ill conditioned**, by one cause: `apprgrdn.m` divides differences of the value by steps of 2e-10 (1e-11 times
the parameter, raised to 2e-10), so a rounding error of 1e-13 in a value of 1000 moves the gradient by 5e-4, and the search amplifies it. The
end goes through the measured-noise criterion (`../measured_noise.jl`; `*_noise.csv`, written by `make_noise.m`, `run_matlab.sh make_noise`): MATLAB's own
search, the start and the parameters of the model nudged by 1e-13, 4 runs; the base run reproduces the fixtures bit for bit. An entry that
MATLAB's runs don't move keeps the plain rule. The numbers of iterations and evaluations go through it too. The searches that stop before the first
step (`SV_NO_STEP`) keep the plain rule. For `taylor_weights`, whose optimum is at infinity too, the bound exceeds the parameters: it asserts nothing on them
(`taylor_iter` does). `@test_broken`: the end of `planner_costpush` (the same cause: `phi_y` is 269 at MATLAB's end, 5e10 at that of one of its perturbed
runs, 3e12 in Dynare.jl on the M4); `planner_costpush_iter` tests the same model with 6 iterations; and the Hessian of `sw_all_iter`, 10
iterations into the search on 36 parameters and at another point than MATLAB's (2.5e-5 apart, within the criterion), where 2 of the 1296 entries miss it. What tests the port of the routine is therefore 1 and the replays with MATLAB's values, where nothing is
ill conditioned; what tests the commands is the objective at MATLAB's points and the end.

## Cases

| Cases | What they cover |
| --- | --- |
| `rosenbrock*`, `quadratic*`, `scales`, `zeros*` | smooth objectives, 2 to 10 parameters, a negative minimum, zero elements |
| `kink*`, `ravine*`, `corner`, `waves*` | objectives that aren't smooth, jumps over a ravine, local minima |
| `wall_*`, `cliff*`, `start_*`, `gradient_*` | `Inf`, NaN or 1e8 next to the start, at the start, under the line search, in the gradient |
| `unused*`, `plateau*` | an element without effect: "flat in certain directions", the recovery, "Ravine with a flat bottom" |
| `flat*`, `tub*`, `constant`, `steps*` | zero gradients at the start and later |
| `stripes*` | the best point isn't the last one: "Re-run from recorded point" |
| `descent` | no minimum |
| `maxiter_*`, `dilation_*`, `gradient_step*`, `tolerances_loose`, `display_*`, `silent` | the options |
| `basic` ... `not_linear`, `suite_commands` | `osr` with `optim_weights`; two commands in a file |
| `unit_root_*`, `start_no_solution` | variables without or with an infinite variance; a start without solution (no step: the gradient of 1e8 is zero) |
| `taylor_*`, `planner_*` | steady states computed by a block or numerically; welfare at orders 1 and 2 (these need the preprocessor of Dynare 7.2) |
| `one_param`, `sw_one`, `bounds`, `maxit`, `tolf` | errors |
| `sw_*`, `nkm_iter` | Smets and Wouters (2007) with 4 and 5 parameters (complete; `sw_four_step` with larger steps of the gradient) and 36 (10 iterations); NKM with the piecewise Kalman filter (2 iterations) |

## MATLAB's behaviour kept in the port

- The last point is returned, not the best one (`stripes*`).
- A point without a value under the line search divides the step by 5.1, but one next to the end of the line search, in the gradient, ends the search
  (exit flag -4).
- `MaxIter` is tested by equality: a number that isn't an integer is no limit (`maxiter_half`).
- `LBGradientStep` is the relative step of the gradient, not only its lower bound.

## Differences from MATLAB

- **One parameter** (pydynare's `DYNARE_BUGS.md` #975, confirmed): `solvopt.m` prints "Argument X has to be a row or column vector of dimension > 1."
  and returns without its results, so MATLAB stops with 'Output argument "f" ... not assigned'. Dynare.jl raises SolvOpt's message.
- `estimation` prints the iterations and warnings only with `verbosity` in `optim`, as with the other optimizers; `osr` prints them by default, as MATLAB.
