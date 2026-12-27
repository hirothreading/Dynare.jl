# `osr`: parity with MATLAB Dynare 7.2

`test_osr.jl` runs the cases of `cases.txt` (a `.mod` file, macro definitions, and the commands added at its end) with `dynare()` and
compares with `fixtures.csv`, `traces.csv`, `points.csv` and `info.csv`, written by `make_fixtures.m` (run with `run_matlab.sh`,
under a minute) on the stock Dynare 7.2 files. Machine, versions and date: headers of the files. Sources of the models: `SOURCE.md`.
To record the search, the script runs copies of `penalty_objective_function.m` and `dynare_minimize_objective.m` with added lines that
store values.

Tolerance: `|Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)`, by name. An optimizer amplifies the rounding differences between the two
programs, so four things are compared apart:

1. **The optimizer.** `csminwel1` gets MATLAB's value at each point it asks for: it must ask for the points of MATLAB in order,
   and end with its optimum, value, counts, exit flag and message.
2. **The objective.** At all the points of MATLAB's search and at fixed points around the start (13 multiples of the
   start, and each parameter multiplied by 0.7, 3 and -1; many have no solution): the loss, the error code (`info(1)`), the penalty
   (`info(4)`), the variances and covariances (`vx`).
3. **The command at MATLAB's optimum.** The last `osr` again, with MATLAB's optimum in the place of the search, then the commands after
   it: `oo_.osr`, the parameters, `oo_.dr.ys`, `ghx`, `ghu`, `oo_.mean`, `oo_.var`, autocorrelations, IRFs, welfare.
4. **The search of Dynare.jl from beginning to end**: all the results of item 3 at the end of its own search. Where `MaxIter` is 10 or
   less, also the numbers of iterations and evaluations, the exit flag and the message.

The searches that make steps, and seven of the replays, are ill conditioned; they are compared with the measured-noise criterion of
`../measured_noise.jl` (next section). Everything else has the plain tolerance.

The cases with a `planner_objective` need the preprocessor of Dynare 7.2 (`DYNARE_PREPROCESSOR`); the pinned one rejects them.

## Cases

| Cases | What they cover |
| --- | --- |
| `basic`, `one_param*`, `params_order` | four parameters, one, two in another order than their declaration |
| `covariance*`, `weight_expression` | the weight of a covariance, alone or not; the same pair twice (the preprocessor stops); weights that are expressions |
| `suite_correctness`, `suite_algo_4`, `union*` | the commands of Dynare's test suite: four and two commands in a file; 15 parameters and non-stationary variables without a weight |
| `two_commands`, `two_draws` | `maxit` and the order hold for the second command, which has other parameters; three searches that all draw random numbers: the stream goes on from one to the next |
| `maxit*`, `tolf`, `optim_*` | `maxit` and `tolf` (deprecated; `tolf` goes through `num2str`: five significant digits), `maxit` after the `MaxIter` of `optim`, the keys of `optim` |
| `stoch_simul_*`, `not_linear` | the order from an earlier `stoch_simul`; `stoch_simul` after `osr`; options of `stoch_simul` and a variable list; `model` instead of `model(linear)` |
| `unit_root_*`, `two_unit_roots_*`, `qz_criterium` | non-stationary variables without a weight (finite loss), with one, with a covariance (infinite: penalty everywhere), with a zero weight (doesn't count) |
| `not_current` | a variable that doesn't appear at the current period: MATLAB's test can't fail |
| `start_no_solution*`, `start_recovers` | a start where the model has no solution: the search starts from the penalty, and stays there or leaves |
| `taylor_*` | a nonlinear model: with a `steady_state_model` block, a numerical steady state, a parameter that changes it, a block that is wrong away from the start |
| `planner_*` | `planner_objective`: orders 1 and 2, linear-quadratic (`planner_lq*`), `huge_number`, no discount (infinite welfare), a complex objective, a start without solution, two commands, then `evaluate_planner_objective` |
| `installed_example_algo_9`, `bounds_algo_9` | CMA-ES with `osr_params_bounds`: the end of a search with the draws of Dynare.jl, and all the results at MATLAB's optimum (MATLAB's draws replayed: `../cmaes_commands`) |
| `bounds_algo_4`, `bounds_algo_8`, `algo_*` | bounds with an optimizer that has none, the optimizers that `osr` rejects: errors |
| `order_*`, `infinite_weight`, `nan_*`, `backward`, `no_shock`, `maxit_algo_8`, `loglinear`, `no_params`, `no_weights`, `weights_and_objective`, `bounds_before_params`, `planner_analytic` | what MATLAB, or its preprocessor, rejects |

## Measured noise of the searches and the replays

csminwel's gradient is `(f(x + 1e-6) - f(x))/1e-6`. The two programs give the same objective to about 1e-14, so their gradients agree to
about 1e-9 or 1e-8 only, and each iteration amplifies the difference; the objective is flat at its minimum, which leaves the
parameters free. MATLAB's own end moves as much: `make_noise.m` (run with `run_matlab_noise.sh`, about four minutes, on the machine of
the fixtures and the stock files) measures it.

- **Searches** (`noise.csv`). `make_fixtures.m` runs again with every parameter `p` of the model, the start of the search included,
  replaced by `p*(1 + 1e-13*s)` when `osr.run` starts: 4 runs, signs from the seed of `../dsge_mod_sweep` (20261222). In a file with several
  commands a value is replaced once (at a later command only if the file has set the parameter again). The base run reproduces
  `fixtures.csv` bit for bit in all 49 cases. The move is the largest of the 4 differences, for every value of the fixtures.
- **Replays** (`noise_replays.csv`). The model doesn't enter there: csminwel gets recorded values, and its data are the start and the
  initial inverse Hessian. The equivalent measure is MATLAB's own `csminwel1.m` replayed on `traces.csv`, then 4 times with each
  element of the start and of the diagonal of the initial inverse Hessian replaced by `v*(1 + 1e-13*s)`. The base replay asks for
  the points of `traces.csv` bit for bit in all 51 runs.

Listed by cause (`OSR_ILL_CONDITIONED`): every search that makes steps, 39 cases, whether or not it meets the plain tolerance on some
machine; the test checks that each may be listed (`measured_noise_listable`) and that no other may, except `planner_no_discount`, where the
nudged discount factor `1 - 1e-13` makes MATLAB's infinite welfare finite: a jump, not noise, so it keeps the plain rule, which it
meets. The criterion works entry by entry: an entry that doesn't move keeps the plain rule. `OSR_REPLAY_ILL_CONDITIONED`: the seven
replays of which a point may be listed.

**Outcome** (Apple M4, 2026-12-27, Julia 1.12.5): the 39 searches and the 7 replays meet the criterion; none is `@test_broken`. Largest gap
over bound: 0.41 in the searches (`planner_costpush_iter3`: autocorrelation, gap 1.4e-7, move 3.5e-8), 0.18 in the replays. Without the
criterion 38 of the 39 searches would miss the plain tolerance (gaps of the parameters 1e-9 to 1e-5, and more in the four cases below), and 5
of the 7 replays.

**Where the bound says little.** For the parameters of three searches the bound is larger than the parameters: `basic` (up to 370 times, and 1.2 times for the objective; one of
MATLAB's four nudged searches ends elsewhere, with an objective 0.05 higher), `planner_costpush` (440 times) and `planner_suite` (3
times), whose optimum is at infinity. In `union_long` it is 20 %. There the end of the search isn't a test; the items 1 to 3 are. In the other
cases the bound of the parameters is below 3e-4 of their value.

## Differences from MATLAB

- **Two unit roots or more** (`two_unit_roots_weighted`): **MATLAB's finite loss is the fault.** `get_variance_of_endogenous_variables.m`
  takes a variable for stationary when *any* of its loadings on the unit-root vectors is zero (`any(abs(ghx*u) < tol, 2)`), where *all*
  must be. A random walk that loads on one of two unit roots then gets a finite variance, although its variance is infinite, and `osr`
  minimizes a number without meaning; the `stoch_simul` that follows finds the variable nonstationary (NaN). Dynare.jl gives the
  penalty of an infinite loss, as MATLAB does with one unit root, with which it is compared. The same fault in the point 9 of
  `qz_criterium` (`vx` only; the loss is infinite in both).
- **A start without solution** is reported by a warning. MATLAB's test of the first evaluation (`if info~=0`, on a vector with a
  zero) can't succeed (pydynare's `DYNARE_BUGS.md` #90, confirmed: `start_no_solution*`), so that it prints `1e+08` and
  goes on. Dynare.jl goes on too, from the same penalty.
- `taylor_steady_numerical`, point 11: the penalty (`info(4)`) is 229.9 in Dynare.jl and 166.6 in MATLAB, `@test_broken`. With
  `pi_star = -1` there is no steady state; the numerical solver of each program stops elsewhere, in complex numbers. The other
  points without a steady state agree.
- `no_shock`: a model without `varexo` stops with the message of `stoch_simul`; MATLAB with an index out of bounds.
- `nan_other_parameter`: both stop at the end, Dynare.jl because the solver of the steady state failed, MATLAB because the
  steady state has NaN.
