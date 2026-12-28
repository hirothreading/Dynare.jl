# Simulated annealing (`opt_algo = 2`, `mode_compute = 2`): parity with MATLAB Dynare 7.2

`test_simulated_annealing.jl` compares `src/estimation/simulated_annealing.jl` (the port of `matlab/optimization/simulated_annealing.m`), `osr` with
`opt_algo = 2` and `osr_params_bounds`, and `estimation` with `mode_compute = 2` with fixtures written by `make_fixtures.m` (run with
`run_matlab.sh`, about five minutes) on the stock Dynare 7.2 files. Machine, versions and date: headers of the files. Models: `SOURCE.md`. For
`osr` and `estimation` the script runs a copy of `dynare_minimize_objective.m` whose call of the routine records the evaluations
(`annealing_recorder.m`); the routine itself is Dynare's.

**The draws are MATLAB's.** The routine calls `rand(1,1)` only, on the stream that `dynare` seeds with 0 (`mt19937ar`), which `MatlabTwister`
reproduces. Nothing is replayed from a file: each search makes MATLAB's draws, and as many (the next number of the stream is compared after each
search). The second search of a file goes on in the stream (`suite_commands`, `two_commands`, `sw_four_twice`), and `set_dynare_seed` changes it (`seed`).

## What is compared

1. **The routine** (`replays.txt`: analytic objectives of `annealing_objective.m`, only `+ - * /`, `floor` and comparisons): the points 1 to 40,
   every 41st and the last one, the end, its value, the numbers of evaluations, of accepted points and of draws outside the bounds, the last
   temperature and step lengths, the exit flag, the message; what is printed in `display_*`. Tolerance `1e-12 * max(1, |MATLAB|)`.
2. **`osr`** (`cases.txt`): the command from beginning to end, all its results; its last search again with the points as in 1; the objective, the
   error code and the penalty at these points; the bounds and options that the routine gets. MATLAB's errors.
3. **`estimation`** (`est_cases.txt`): the same, and what follows the search: the Hessian with hessian.m (1e-6 relative to `sqrt(|H_ii H_jj|)`,
   as `../hessian`), the standard deviations (1e-5 relative) and the Laplace approximation (1e-4).

Tolerance of 2 and 3: `1e-9 * max(1, |MATLAB|)`.

The points don't depend on the values except through comparisons, so the search is MATLAB's bit for bit until rounding decides one. **Ill
conditioned, by cause**: the points that the search compares differ in value by about the temperature, and the search goes on until the temperature is far
below the rounding error of the value. A case is listed when its last temperature is below `1e-9 * max(1, |value|)` (`sa_ill_conditioned`; no
list of names). Its end goes through the measured-noise criterion (`../measured_noise.jl`; `*_noise.csv`, written by `make_noise.m`, `run_matlab.sh
make_noise`: the start and the parameters of the model nudged by 1e-13, 4 runs; the base run reproduces the fixtures bit for bit); an entry
that MATLAB's runs don't move keeps the plain rule. The evaluations before that temperature keep the plain rule in all the cases. The Hessian of
`estimation` goes through the criterion entry by entry after every search, as in `../cmaes_commands` (second differences of a value of about 1000
over the square of the step). So does the value itself at the points of `estimation` where minus the log posterior is above 1e4 (993 at the mode; one
point, with a standard deviation of 0.022: 4.0e-8 relative from MATLAB's); MATLAB's moves at the points are in `est_point_noise.csv`.

## Cases

| Cases | What they cover |
| --- | --- |
| `rosenbrock*`, `quadratic*`, `kink`, `waves*`, `steps` | one to six parameters, local minima, ties |
| `binds*`, `one_sided`, `equal_bounds` | optima and starts at a bound, a range of zero |
| `wall_*`, `start_*`, `constant` | `Inf`, NaN or 1e8 next to the start or at it; the search never accepts such a point from one with a value, and never leaves a NaN start |
| `maxiter_*`, `neps_*`, `rt_*`, `temperature`, `cycles*`, `steps_*`, `tolerance`, `display_*` | the options |
| `bounds_all`, `one_sided`, `binds`, `basic`, `no_bounds` | `osr` with bounds on all the parameters or some, at an optimum, `huge_number`, without the block |
| `one_param` ... `not_linear`, `suite_commands`, `seed` | `optim_weights`; `optim`; two commands; `set_dynare_seed(7)` |
| `unit_root_weighted`, `taylor_*`, `start_recovers`, `start_no_solution` | 1e8 everywhere; regions without solution; a start there |
| `planner_*` | welfare (these need the preprocessor of Dynare 7.2) |
| `start_outside`, `temperature`, `maxit`, `tolf`, `bounds_then_csminwel` | errors |
| `sw_*`, `nkm_iter` | Smets and Wouters (2007) with 4, 5 and 36 parameters, NKM with the piecewise Kalman filter (60 evaluations) |

The options `nt`, `ns`, `neps`, `TolFun` and `MaxIter` of `cases.txt` and `est_cases.txt` shorten the searches: with the defaults a search makes at
least 1000 evaluations for each parameter, 100 at each temperature. Only `bounds_all` is a search of `osr` with all the defaults, none of `estimation`.

## MATLAB's behaviour kept in the port

- `MaxIter` counts evaluations; at the limit the last one is not used, and at least two are made (`maxiter_1`).
- The number of iterations that Dynare reports is the number of evaluations.

## Differences from MATLAB

- **A start outside the bounds, a temperature that isn't positive**: `simulated_annealing.m` prints a message and returns without its results, so MATLAB
  stops with 'Output argument "fopt" ... not assigned'. Dynare.jl raises the message.
- **The warning for an unknown key of `optim`** names another optimizer in MATLAB (`solveopt: Unknown option`; pydynare's `DYNARE_BUGS.md` #26, confirmed).
- **Display**: the vectors are printed with two blanks between the elements; with `verbosity` 2 and more MATLAB repeats the text of a line for each element
  of the vector (`new step length(vm)  1.050new step length(vm)  1.050...`), Dynare.jl prints the line once. `estimation` prints only with
  `verbosity` in `optim`, as with the other optimizers; `osr` prints by default, as MATLAB.
- **The stream**: draws made by other commands between two searches move MATLAB's stream, not this one; a second `set_dynare_seed` with the same seed doesn't
  start it again; the algorithms other than `mt19937ar` are replaced by it.
