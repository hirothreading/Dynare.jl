# The option `prior_trunc` of `estimation`: MATLAB Dynare 7.2 parity

Dynare.jl: `mode_search_bounds`, `mcmc_prior_bounds` (`src/estimation/generalized_priors.jl`). MATLAB (Dynare 7.2):
`estimation/{dynare_estimation_init,dynare_estimation_1,prior_bounds,check_prior_bounds,dsge_likelihood,mode_check,
check_posterior_sampler_options,posterior_sampler_initialization,posterior_sampler_iteration}.m`,
`utilities/estimation/{set_mcmc_prior_bounds,tune_mcmc_mh_jscale_wrapper}.m`.

`prior_trunc` is the probability cut from each tail of every prior. Its default is **0** (`default_option_values.m`: the bounds are
the support; 1e-10 only with the slice sampler). MATLAB's `options_.prior_trunc` stays in force for the `estimation` commands that follow.

## Which bounds MATLAB uses

"Search": `prior_bounds(prior_trunc)` cut by the bounds of `estimated_params`. "Prior": `prior_bounds(prior_trunc)` alone.

| Consumer | Bounds |
|---|---|
| Check of the starting values (error) | search |
| Mode search: the box of the optimiser, the penalty of the objective (codes 41, 42) | search |
| Hessian after the search, Laplace approximation | search: `Inf` outside, so a mode on a bound has a Hessian with `Inf` and `NaN` |
| `mode_check` | search |
| MCMC: check of the mode, initial points, `mh_tune_jscale` | prior |
| MCMC: proposals | **search** |

The last line contradicts the manual ("no consequences for the MCMC") and the comment "Reset bounds as lb and ub must only be
operational during mode-finding" of `dynare_estimation_1.m`: `posterior_sampler_iteration.m` reads `sampler_options.bounds`, which
`dynare_estimation_init.m` (line 576) sets to the search bounds before `set_mcmc_prior_bounds.m` runs, and which the second call of
`check_posterior_sampler_options.m` leaves alone. Dynare.jl follows the code. The replay `pt_small 0` shows it: proposals of the
correlation between its prior's bound (-1) and that of `estimated_params` (-0.9) are rejected.

## Files

| File | What it is |
|---|---|
| `pt_small.mod` | The small model (`pb_model.inc`) with four priors whose 5% quantiles bind at the mode. |
| `cases_trunc.txt` | Starting values inside and outside the bounds: one `.mod` file per case. |
| `make_fixtures_trunc.m` | The MATLAB script: `PART=trunc ./run_matlab.sh`. |
| `fixtures_trunc.csv` | `model,trunc,point,quantity,name,value`: bounds, objective and penalty, mode, Hessian, `mode_check`. |
| `fixtures_trunc_cases.csv` | `case,quantity,text`: whether each case stops, and the message. |
| `fixtures_trunc_replay.csv` | `case,kind,index,values`: the MCMC runs with their random numbers. |
| `test_prior_trunc.jl` | The Julia test. |
| `test_declared_moments.jl` | The starting value without an initial value, `p1`, `p2`: the declared numbers, with `==`, on the rows `start`, `p1`, `p2` of `fixtures_priors.csv` and `fixtures_models.csv`. |

Models: `pt_small`, `pb_sw2007`, `pb_nkm`, with `prior_trunc` not set, 0 and 0.05.

## Tolerance

`|Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)`; the finite entries of the Hessian 1e-6 relative to its diagonal
(`../newrat_sw2007`). The end points of the searches are printed, not tested: the modes lie on bounds. What is tested is the objective, the
Hessian and `mode_check` at MATLAB's end point.

## How it was run

MATLAB R2026a, Dynare 7.2 (arm64), stock files (`../_common/use_stock_dynare72.m`), Apple M4 Mac mini, 2026-12-24. MATLAB can
crash at exit after the script has finished (exit status 137): judge by the line `TIMING: replay` of the log.
