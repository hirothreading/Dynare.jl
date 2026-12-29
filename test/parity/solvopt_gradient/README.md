# SolvOpt with an analytic gradient: parity with MATLAB Dynare 7.2

`osr(opt_algo = 101, analytic_derivation)`, `estimation(mode_compute = 101, analytic_derivation)` and `method_of_moments(mom_method = GMM, mode_compute = 101, analytic_jacobian)` at
order 1. In all three commands MATLAB's `dynare_minimize_objective.m` (case 101) gives `solvopt.m` the gradient through `analytic_gradient_wrapper.m`: none falls back on finite
differences. Ported: the branches of `solvopt.m` with `app = 0` (`src/estimation/solvopt.jl`, keyword `gradient`). Without a gradient: `../solvopt`.

Sources of the models: `SOURCE.md`. Fixtures: `make_fixtures.m`, run with `run_matlab.sh` on the stock Dynare 7.2 files (about ten minutes on the Mac Pro, half of it the Hessian of `sw_all_iter`); `make_noise.m` runs it five
times. Machine, versions and date: headers of the files. MATLAB R2025b on the Mac Pro crashes at exit after the last line, `make_fixtures: done`. For the commands the script runs a copy of
`dynare_minimize_objective.m` in which `gradient_recorder.m` records every call of Dynare's wrapper; the routine and the wrapper are Dynare's.

## What the gradient changes in `solvopt.m`

- The step of the search along a line aims at 3.3 steps instead of 6.3.
- An element of the gradient of at most 1e-30 in absolute value at a normal end gives the exit flag -13, "Result may be inaccurate in the coordinates. The function is flat at the optimum."
- The messages lose "The above warning may be reasoned by inaccurate gradient approximation."
- `LBGradientStep` keeps one effect: `TolX` is at least 100 times it (`gradient_step_big`).
- Each gradient but the first is an evaluation of its own in `funcCount`.
- A gradient with NaN or `Inf`, or a norm below 1e-16 times the number of parameters, at the start: exit flag -4, no step. NaN or `Inf` later: -4, at the last point. Zero later: back along the
  last step up to ten times, -8 at the third time.

## What is compared

1. **The routine** (`replays.txt`: the analytic objectives of `../solvopt/solvopt_objective.m`, their gradients in `objective_gradient.m`, and gradients changed on purpose) **and every search of
   the commands, with MATLAB's values and gradients**: the routine must ask for a value where `solvopt.m` does and for a gradient where `solvopt.m` does, in order, at MATLAB's points (1e-9), and end
   with MATLAB's point, value, counts, exit flag and message; what it prints, in the cases with the flag `o`.
2. **The objectives and gradients of Dynare.jl at all of MATLAB's points**: the value 1e-9, the gradient 1e-7 (`../analytic_derivation`), of GMM 1e-9 relative to its terms (`../mom_analytic`)
   (`nkm_iter`: see below).
3. **The searches with Dynare.jl's own values**: the end of the routine on the analytic objectives and of the commands, with what follows from it.

Tolerance where nothing else is said: `1e-9 * max(1, |MATLAB|)`. After `estimation`: the Hessian 1e-6 relative to `sqrt(|H_ii H_jj|)`, the standard deviations 1e-5 relative, the Laplace
approximation 1e-4 (`../solvopt`, `../hessian`); the standard errors of GMM 1e-8 relative (`../mom_analytic`).

### Ill conditioned, listed by cause

With numerical gradients (`../solvopt`) every search that makes a step is listed: a rounding error of the value is divided by a step of 2e-10. That cause is gone. What is left:

- **A search that runs until SolvOpt's stopping criteria are met**: they ask for steps of 1e-6 where the values differ by 1e-12, so that the last decisions (accept a step, change its size, dilate the
  space along the difference of two gradients) are made on rounding errors. Listed: where it ends (the parameters), what is computed from the parameters (variances, moments,
  Hessian, standard errors, Laplace approximation, J test) and the numbers of iterations and evaluations. Measured-noise criterion (`../measured_noise.jl`): MATLAB's own runs with the start and
  the parameters of the model nudged by 1e-13, 4 runs (`*_noise.csv`, `make_noise.m`).
- **Finite differences of the model's derivatives** (`analytic_derivation_mode = -2`: `nkm_iter`, `sw_four_unset`): the same quantities, also when `MaxIter` stops the search, and for
  `nkm_iter`, where both sides take these differences, the gradients at MATLAB's points: rounding errors divided by steps of about 1e-5, in gradients of up to 5e5
  (`est_trace_noise.csv`: MATLAB's gradient at the same evaluation of its nudged runs).
- **Not listed, plain rule**: everything in the searches that make no step (flag `n`) or that `MaxIter` stops in their first iterations (`m`); in every search the value at the end (the error of
  the parameters enters it squared; but from the second stage of GMM on, where the weighting matrix comes from the stage before), the exit flag and the message; all of 1, and of 2 but the
  gradients of `nkm_iter`.
- An entry that MATLAB's runs don't move by more than a tenth of the plain tolerance keeps the plain rule, as everywhere.

The objective `stripes` of `../solvopt` isn't used here: it is discontinuous, the search closes in on its jump until two gradients differ by 1e-14, and the direction of the next dilation, their
difference, is then rounding noise even with MATLAB's values. "Re-run from recorded point" is tested by `gradient_reversed`.

## Cases

| Cases | What they cover |
| --- | --- |
| `rosenbrock*` ... `waves*` | the objectives of `../solvopt`, smooth and not, with walls, cliffs and local minima |
| `unused*`, `plateau*` | an element of the gradient that is exactly zero: exit flag -13; "flat in certain directions" and the recovery (-11) |
| `gradient_nan` ... `gradient_small`, `constant`, `steps`, `start_*` | the first gradient has NaN or `Inf`, or is zero, or the start has no value: no step |
| `gradient_*_later`, `gradient_zero_beyond`, `flat*`, `tub*` | NaN, `Inf` or zero later |
| `gradient_zero_one`, `gradient_reversed` | a wrong gradient: one element always zero, the opposite sign |
| `maxiter_*`, `dilation_*`, `gradient_step*`, `tolerances_loose`, `display_*`, `silent` | the options |
| `osr_cases.txt` | `osr_example.mod` with 2 and 4 parameters, a covariance, two commands (the option holds for the second), the keys of `optim`, `analytic_derivation_mode` 1 and -2, a unit root; models with a steady state other than zero; starts without a value; one parameter |
| `est_cases.txt` | Smets and Wouters (2007) with 4 parameters (complete, also with the univariate filter and other tolerances) and 36 (5 iterations); the NKM without its constraint; one parameter |
| `mom_cases.txt` | GMM: a small linear model, An and Schorfheide with the penalized estimator and with three stages, Smets and Wouters (two stages), the NKM; one parameter |

## MATLAB's behaviour recorded here, and differences

- **`osr`: another objective.** With the option MATLAB minimizes the weighted second moments about zero (`../analytic_derivation`). At MATLAB's points the test adds the products of the steady states to
  Dynare.jl's objective and gradient (`level`, `taylor_iter`; zero in the others). The end of these two searches isn't compared; that of `level` has a smaller weighted variance than MATLAB's.
- **`osr` with `analytic_derivation_mode = -2`** (`numerical`): MATLAB stops, 'Unrecognized field name "param_vals"' (`+osr/objective.m` calls `get_perturbation_params_derivs.m` without
  `estim_params_`), though the manual gives `osr` this mode. Dynare.jl runs.
- **`osr`, an infinite variance** (`unit_root_weighted`): MATLAB's second moments are NaN (error code 175), the variances of `osr` without the option `Inf` (174). The value is 1e8 for both and nothing
  shows the code.
- **A start without solution in `osr`** (`start_no_solution`): the gradient is NaN, SolvOpt stops with the exit flag -4 and the start as "optimum", and `stoch_simul` fails after it. The same here, with a
  warning first. (With csminwel Dynare.jl stops before the search.)
- **Smets and Wouters (2007)** has three parameters without a value (`ccs`, `cinvs`, `crdpi`), for which MATLAB switches to `analytic_derivation_mode = -2` (`../analytic_derivation`). The flag `z`
  gives them the value 0, so that both sides take the exact derivatives; `sw_four_unset` is the file as it is.
- **The NKM, a complete search** (`nkm_all`): MATLAB's wrapper computes the derivatives at every point of the search along a line, in mode -2 with finite differences, and stops where one of their points
  has no solution: "fjaco.m: numerical two-sided difference method yields errors in solution algorithm". Dynare.jl computes them only where SolvOpt asks for a gradient, and goes on.
- **One parameter**: SolvOpt refuses it; MATLAB stops at the missing results of `solvopt.m` (pydynare's `DYNARE_BUGS.md` #975), Dynare.jl with SolvOpt's message.
- **NKM in GMM** (`nkm_moments`): MATLAB stays in mode 0, Dynare.jl takes mode -2 (`../mom_analytic`).
- The manual lists 101 among the optimizers of `estimation` that use the analytic gradient, as the code does.
