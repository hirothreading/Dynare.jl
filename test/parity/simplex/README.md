# Dynare's simplex optimizer (`opt_algo = 8`, `mode_compute = 8`): parity with MATLAB Dynare 7.2

`test_simplex.jl` compares `src/estimation/simplex.jl` (the port of `matlab/optimization/simplex_optimization_routine.m`), `osr` with
`opt_algo = 8` and `estimation` with `mode_compute = 8` with fixtures written by `make_fixtures.m` (run with `run_matlab.sh`, about
three minutes) on the stock Dynare 7.2 files. Machine, versions and date: headers of the files. Models: `SOURCE.md`. For `osr` and
`estimation` the script runs a copy of `dynare_minimize_objective.m` whose call of the routine records every evaluation
(`simplex_recorder.m`); the routine itself is Dynare's.

## What is compared

1. **The routine** (`replays.txt`: analytic objectives of `simplex_objective.m`, only `+ - * /` and `floor`). Twice: with
   MATLAB's value at each point that the routine asks for, and with Julia's own values. Every point in order (hence every
   vertex), the end point, its value, the numbers of iterations and evaluations, the exit flag; what the routine prints in the cases with
   the flag `o`. Tolerance `1e-12 * max(1, |MATLAB|)`.
2. **`osr`** (`cases.txt`): MATLAB's searches with MATLAB's values (as in 1); the objective, the error code and the penalty at all
   of MATLAB's points; then the command from beginning to end: all its results, the counts, the exit flag, the message, and its
   last search point by point. MATLAB's errors.
3. **`estimation`** (`est_cases.txt`): the same three things, and what follows the search: MATLAB computes the Hessian with hessian.m, as
   after csminwel. The Hessian is compared with the tolerance of `../hessian` (1e-6 relative to `sqrt(|H_ii H_jj|)`), and where it is
   positive definite the standard deviations (1e-5 relative) and the Laplace approximation (1e-4).

Tolerance of 2 and 3: `1e-9 * max(1, |MATLAB|)` (the replays: 1e-12). A simplex search only compares values and combines points, so it
doesn't amplify the rounding differences between the two programs as a numerical gradient does: most searches ask for MATLAB's points bit
for bit. They part where rounding errors decide a comparison, or where the start differs:

- **Measured-noise criterion** (`../measured_noise.jl`; `osr_noise.csv`, written by `make_noise.m`, `run_matlab.sh make_noise`, two minutes;
  the base run reproduces `osr_fixtures.csv` bit for bit in every case) for the ends of `start_recovers`, `taylor_weights`,
  `taylor_numerical`, `planner_suite`, `planner_o2`, `planner_costpush` (the optimum of the rule is at infinity: near the end the values differ by
  1e-17) and `after_csminwel` (the start comes from csminwel). The bound of the parameters says little in the first six; the cases
  `*_iter` (short searches of the same models) keep the plain rule.
- **`@test_broken`**: the ends of `start_zero` (the same cause) and `union` (the steps of its zero parameters change the objective by
  1e-14 or less, so that rounding decides the order of the first vertices). The criterion doesn't apply there: its perturbation
  makes a zero parameter 1e-13, for which the first simplex has another step, and MATLAB's move is a jump. `start_zero_iter` and
  `union_no_zero` (the same models without these causes) keep the plain rule.
- **`@test_broken`**: the Hessian of `sw_all_iter`, 40 iterations into the search and far from the mode, has one entry 4.1e-6 from
  MATLAB's (tolerance 1e-6): relative differences of 3e-14 of the objective, divided by the square of the step.

## Cases

| Cases | What they cover |
| --- | --- |
| `rosenbrock*`, `quadratic*`, `mckinnon` | reflections, expansions, both contractions, restarts; a negative minimum; one to ten parameters |
| `zeros*`, `wall_inf_zero` | zero elements of the start (`zero_delta`) |
| `steps*` | ties and shrinks |
| `wall_inf*`, `wall_big`, `start_*`, `nan_region` | a region without solution next to the start: `Inf` with the exit flag 0 (`dsge_likelihood.m`), 1e8 with the flag 1 (`osr.objective`), `Inf` and `NaN` with the flag 1 |
| `steep*` | "improving too slowly" |
| `flat*`, `jump*` | no significant improvement |
| `maxiter_*`, `maxfcall_*`, `both_limits` | the limits, also those that the count jumps over |
| `size_*`, `coefficients`, `plain_expansion`, `random_*` | the fields of `options_.simplex`; the coefficients and the random draws can't be set by an option of Dynare |
| `*_iter`, `optim_*` | short searches; the keys of `optim` |
| `suite_algo_8` | the four commands of the test suite's `osr_obj_corr_algo_8.mod` |
| `planner_*` | `planner_objective` (they need the preprocessor of Dynare 7.2) |
| `sw_four_all`, `sw_five*`, `sw_all_*`, `nkm_iter` | Smets and Wouters (2007) with 4 parameters (complete search, finite Hessian), 5 (complete, the end next to a bound: no Hessian), 36 (short, and until the limit of the evaluations); NKM with the piecewise Kalman filter (short) |

The random draws: MATLAB's `rand` after `rng(0, 'twister')`, which `MatlabTwister(0)` reproduces.

## MATLAB's behaviour kept in the port

- `MaxIter`, `MaxFunEvals` and `MaxFunEvalFactor` hold for each round, not for the search: with `MaxIter = 7` the routine makes 18
  iterations. The limits are tested by equality at the end of an iteration: when the number of evaluations jumps over
  `MaxFunEvals`, the search stops without another round (`maxfcall_22`).
- The flag of a round that improves too slowly is never cleared: each later round makes one iteration (`steep`), and the message
  is still "The function converged to a solution x.", with the exit flag 1.
- After an expansion, the point 1 per cent beyond replaces it even when it is worse.
- The value at a point without solution has no penalty.

## Differences from MATLAB

- **A zero element of the start with no solution at its step** (exit flag 0 at `zero_delta`): MATLAB divides `delta(j)`, not `zero_delta`
  (`if y(j)~=0` tests the element after the step), and tries the same point for ever; `zero_wall`: 2000 evaluations of 3
  distinct points, then stopped by the script. Dynare.jl divides `zero_delta`. Only `estimation` can meet it (`osr.objective` always
  returns the flag 1).
- **The random contraction** (pydynare's `DYNARE_BUGS.md` #22, confirmed): `contraction_parameter.random` is not read; whether `psi` is drawn
  depends on `expansion_parameter.random` (`random_contraction_not_drawn`, `random_contraction_drawn`). No option of Dynare sets
  either. `SimplexOptions` has one switch for each coefficient.
- **The printed number of evaluations** after a restart: MATLAB leaves the last digits of the previous, longer number. Dynare.jl prints
  the number.
- `estimation` prints the iterations only with `verbosity` in `optim`, as with the other optimizers of Dynare.jl; MATLAB does by default.
  `osr` prints them by default, as MATLAB.
