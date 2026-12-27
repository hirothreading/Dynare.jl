# CMA-ES in `osr` (`opt_algo = 9`, `osr_params_bounds`) and `estimation` (`mode_compute = 9`): parity with MATLAB Dynare 7.2

`test_cmaes_commands.jl` runs whole commands against fixtures written by `make_fixtures.m` (`run_matlab.sh`, three minutes) on the stock Dynare
7.2 files. The optimizer alone is in `../cmaes`. Machine, versions and date: headers of the files. Sources of the models: `SOURCE.md`.

## Files

| File | Content |
| --- | --- |
| `cases.txt`, `est_cases.txt` | the cases: model, macro definitions, commands; model, options of `estimation` |
| `make_fixtures.m`, `cmaes_copy.m`, `cmaes_recorder.m` | the MATLAB script; a copy of `cmaes.m` with added lines that store values; what they call |
| `osr_fixtures.csv`, `est_fixtures.csv` | the state left by the commands; the start, bounds, deviations and options that `cmaes.m` got in each search (`run<k>`) |
| `*_generations.csv`, `*_draws.csv`, `*_info.csv` | the search at the end of each generation; the draws; messages |
| `make_noise.m`, `nudge_estimation.m`, `osr_noise.csv`, `est_noise.csv` | how far MATLAB's own searches move (`run_matlab.sh make_noise`, seven minutes, after `make_fixtures`) |

Every case runs twice in MATLAB from the seed that `dynare` sets: with the installed `cmaes.m`, then with the copy. The script stops if the
parameters, the value, the counts, the message or the state of the generator at the end differ in a bit.

## What is compared

1. **The command with MATLAB's draws.** The statements of the file run again with a source of draws (`cmaes_rng`) that gives MATLAB's `B*z`
   (why not `z`: `../cmaes/README.md`). `osr`: the objective, the parameters, `oo_.dr` (`ys`, `ghx`, `ghu`), means and variances of the
   `stoch_simul` at the end, the welfare; counts, exit flag, message; every search of the file uses all of MATLAB's draws and no other.
   `estimation`: the mode, the value there, counts and message, then what follows the search: the Hessian (1e-6 relative to
   `sqrt(|H_ii H_jj|)`, as `../hessian`), the standard deviations (1e-5 relative) and the Laplace approximation (1e-4), as `../simplex`.
2. **The last search again, generation by generation**: counts, `sigma`, the best values, the mean, the variances, the weights of the bounds;
   the start, bounds, initial deviations and options are MATLAB's (equal, except for the bounds that `prior_trunc` makes, quantiles that
   the two programs compute with other libraries: plain tolerance).
3. **MATLAB's errors.**
4. **Dynare.jl's own draws.** Another source of normal draws gives another search. It ends when the values of the last generations are
   within 1e-7 of each other (`TolFun`; or the deviations below `TolX`, 1e-7), so its value must be MATLAB's within 1e-6, the bound of `../cmaes`: the
   run of each file by `dynare()`, and five seeds for five `osr` cases and one of `estimation`. The same file run twice gives the same bits;
   `set_dynare_seed` before the command gives another search.

Tolerance of 1 and 2 where nothing else is said: `1e-9 * max(1, |MATLAB|)`.

**Ill conditioned** (measured-noise criterion, `../measured_noise.jl`; the test checks that no other case may be listed for its search), by cause:

- *equal values up to rounding in the last generations*, whose order the last bits decide. `one_param`: the returned point only (1.6e-8), its
  path keeps the plain rule. `sw_four_all`, `sw_five_all`: a value of 1000 has a rounding error of 1e-10 and the search stops at
  differences of 1e-7; the paths part at generation 88 of 106 and 203 of 203;
- *the weights of the bounds*, which cmaes.m sets from the spread of the values of the first generations, where some points are at the lower
  bound of a standard deviation: minus the log posterior is 1e4 to 1e5 there, and moves by 1e-7 to 1e-5 when the point moves by 1e-15
  (measured in Dynare.jl). Relative gaps of 1e-7 and 1e-8 in `sw_five_all`, `sw_four_trunc`;
- *the piecewise Kalman filter's likelihood*, which moves by 3e-7: `nkm_iter` (it meets the plain rule here).

The runs of `make_noise.m` use `B*z`, so its base run isn't the fixture bit for bit: MATLAB itself, without any nudge, leaves its own path in
`sw_four_all` (2.7e-3 in a variance, as Dynare.jl) and `sw_five_all` when the draws have the rounding error of `B'*(B*z)`. So the moves are
measured from the fixture (`measured_noise.jl` says so for results that don't repeat), over the 4 perturbed runs; the base run is not
one of them. The Hessian after every search of `estimation` goes through the criterion too, entry by entry, with its own plain tolerance
(1e-6 times `sqrt(|H_ii H_jj|)`, that of `../hessian`): its cause is the same in all the cases (second differences of a value of about
1000 over the square of the step), and an entry whose measured move is small keeps the plain tolerance. The counts are MATLAB's in all.

The cases with a `planner_objective` need the preprocessor of Dynare 7.2 (`DYNARE_PREPROCESSOR`).

## Cases

| Cases | What they cover |
| --- | --- |
| `installed_example` | `examples/optimal_policy/nk_ramsey_osr.mod` with `-DRamsey=0`: planner objective, order 2, the optimum at the bound of 100 |
| `suite_param_bounds`, `suite_algo_9` | Dynare's test suite: a start outside the bounds and an optimum at one; four commands in a file (the option holds for the next ones, the draws go on) |
| `basic_iter`, `one_param`, `two_params` | without `osr_params_bounds`; one parameter; two in another order than their declaration, each with a row of bounds |
| `binds`, `start_outside` | both optima at a bound; the start moved to the bounds |
| `stale_bounds` | bounds given for the parameter of an earlier `osr_params` hold, by position, for the next one |
| `optim_*` | the keys of `optim`; an unknown one |
| `not_linear`, `taylor_*`, `planner_*` | `model`; a region without solution (`taylor_no_solution`), a numerical steady state; welfare at orders 1 and 2 |
| `unit_root_weighted`, `start_no_solution` | 1e8 everywhere: the search ends at generation 1 (`equalfunvals`) |
| `maxit*`, `tolf`, `bounds_then_csminwel`, `inverted_bounds` | errors |
| `sw_*` | Smets and Wouters (2007), 80 observations: 4 and 5 parameters, complete and short; `prior_trunc`, which narrows the bounds; the infinite bounds of the priors with a start near the region without solution (`sw_open_iter`) |
| `nkm_iter` | NKM with the piecewise Kalman filter, 9 parameters, short; `prior_trunc = 0.2` keeps the first points in a region where the filter is fast |

## Differences from MATLAB

- The draws. MATLAB's `randn` isn't reproduced: they come from Julia's default generator, which each run of a `.mod` file seeds. A csminwel
  search after CMA-ES in the same file doesn't have MATLAB's uniform draws any more (csminwel's stream isn't moved by CMA-ES).
- `inverted_bounds`: both stop, with other messages.
- `estimation` prints the generations only with `verbosity` in `optim`, as with the other optimizers; `osr` prints them by default, as MATLAB.
