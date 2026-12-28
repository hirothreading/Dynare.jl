# Models without lags, without leads, or without either

Parity with MATLAB Dynare 7.2 (stock files) of small models of each kind, through the commands.

| File | Content |
| --- | --- |
| `fwd.mod`, `bwd.mod`, `static.mod`, `mixed.mod` | purely forward, purely backward and static models, and one with lags and leads as the control; `LINEAR = 1`: a linear version |
| `policy.mod` | linear models with an instrument, `KIND` 1 (forward), 2 (backward), 3 (static), 4 (mixed), for `ramsey_model`, `ramsey_policy`, `discretionary_policy` and `osr` |
| `cases.txt` | the cases: model, macro variables, commands. `make_fixtures.m` and the test write the same `.mod` file from a line |
| `make_fixtures.m`, `run_matlab.sh` | write `fixtures.csv`, `info.csv` and the data of the estimation cases (`data_*.csv`) |
| `test_no_lags.jl` | the test |

Tolerance: `|Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)`. No expected value is typed in.

## What is compared
- `stoch_simul`: steady state, eigenvalues (moduli), decision rules in MATLAB's order, a simulation of the rule with fixed shocks, moments, variance decompositions, autocorrelations, IRFs. Order 1 with the default solver, `k_order_solver`, `dr = cycle_reduction`, `loglinear`, `hp_filter`, a variable list; orders 2 and 3; order 2 on linear models (MATLAB goes back to order 1).
- `check`: also with a root of 1 and one above 1 (`*_unit*`, `*_root*`).
- `varexo_det`, `forecast`, `calib_smoother`, the log likelihood of `estimation` at the initial values (full Kalman filter in every period).
- `perfect_foresight_solver` (default, `lmmcp`, `stack_solve_algo = 7`, `solve_algo = 12`, `linear_approximation`, `endogenous_terminal_period`, after `endval`), `simul`, `perfect_foresight_with_expectation_errors_solver`, `extended_path`.
- `ramsey_model`, `ramsey_policy`, `discretionary_policy`; `osr`: the loss at each program's optimum and at MATLAB's, the other results at MATLAB's optimum (the searches are compared in `../osr`).

## MATLAB's behaviour
- Order 2 and above: an error for purely forward models, **static ones included** (their message says "purely forward"), and for purely backward ones. A structurally zero Hessian is tested first.
- `static_pf_lin`: the simulation fails (status 0), in both programs, because it starts at a vector of zeros.
- The eigenvalues of a purely backward model are those of the transition matrix of its states; a static model has none.

## Differences from MATLAB
| Case | MATLAB 7.2 | Dynare.jl |
| --- | --- | --- |
| `fwd_fc`, `static_fc` | `forecast` stops on an empty matrix when there is no state variable | the steady state, with the bands of the variables' variance |
| `fwd_sim`, `static_sim` | `stoch_simul(periods = N)` keeps `N - 1` periods: `simult.m` removes an initial value that `simult_.m` returns only with a lag. The simulated moments are those of one period less | `N` periods; periods 2 to `N` are MATLAB's |
| `fwd_pf_solve12` | "Too many output arguments": `sim1_purely_forward.m` solves every block that is not of type 2, a block of type 1 included, which can only be evaluated | the solution (MATLAB's `fwd_pf_tight`, both with `tolf = 1e-13`) |
| `static_pf_solve12` | `solve_algo = 12`: block by block | the whole model at once: the two paths differ within the solver's tolerance (`@test_broken` at 1e-9; `static_pf_solve12_tight`, with `tolf = 1e-13`, agrees) |
| `bwd_pfwee`, `static_pfwee` | without leads, `oo_.steady_state` becomes the last period of the simulation | the steady state stays |
| `bwd_ep` | `extended_path` runs | an error: not supported yet |
| `fwd_unit_est` | the likelihood with a root of 1 of a forward-looking variable (counted as unstable with `lik_init = 1`) | the same likelihood (`blanchard_kahn_rcond` of `src/estimation/newrat.jl` read the wrong columns of the Jacobian without lags: fixed with this test) |
