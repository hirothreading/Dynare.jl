# Models with a stochastic trend with drift: MATLAB Dynare 7.2 reference fixtures

Targets for `steady` with `nocheck`, `stoch_simul` with a unit root and `calib_smoother` with observation trends and the
diffuse filter, on the models of `test/models/stochastic_trend_drift.mod/` (`calib1.mod`, its MATLAB twin
`calib1_matlab.mod`, `data.csv`) and `test/models/stochastic_trend_drift/trend1.mod`. MATLAB R2026a (26.1.0.3276743,
Update 3), Dynare 7.2 (arm64), Apple M4 Mac mini, 2026-12-21; `./run_matlab.sh` (about 10 s of MATLAB). Tolerance:
`|Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)`. Test: `test_trend_models.jl`.

The model: `ypot = ypot(-1) + g + 0.2*ep` (a random walk with drift `g = 2`), `y = ygap + ypot`, a stationary gap.
Its static model has no solution: the static form of the `ypot` equation has the residual `-g` at every point.

## What MATLAB Dynare 7.2 does

| Run (`.mod` here) | What it is | MATLAB 7.2 |
|---|---|---|
| `calib1_matlab` | unchanged copy of `calib1_matlab.mod`: `steady_state_model` (`y = ypot = 100`), `steady(nocheck)`, `stoch_simul(order=1)`, `observation_trends; y (g);`, `varobs y`, `calib_smoother(datafile='data.csv', first_obs=2, diffuse_filter)` | runs. Steady state = the block's values (not checked); decision rules with the unit root (eigenvalue moduli 0.754, 1, 1.061); the diffuse smoother (`lik_init = 3`, multivariate: `missing_DiffuseKalmanSmootherH1_Z`), 100 periods |
| `calib1_matlab_2obs` | the same with `varobs y infl` (as `calib1.mod`) | runs; the smoother **switches to the univariate diffuse filter** ("DsgeSmoother: Switching to univariate filter. This is usually due to co-integration and/or having fewer stochastic trends than observables. This is unproblematic."), `missing_DiffuseKalmanSmootherH3_Z` |
| `calib1_matlab_nodiffuse` | `calib1_matlab` without `diffuse_filter` | `steady` and `stoch_simul` run; `calib_smoother` stops: "Blanchard & Kahn conditions are not satisfied: no stable equilibrium." (`lik_init = 1` needs a stationary model) |
| `calib1_matlab_noblock` | `calib1_matlab` without the `steady_state_model` block | `steady` stops: "Impossible to find the steady state (the sum of squared residuals of the static equations is 4.0000). ...", after "DYNARE_SOLVE (solve_algo=2\|4): the Dulmage-Mendelsohn decomposition returned a non-square block. This means that the Jacobian is singular." Residual of equation 2 (`ypot`): -2 |
| `calib1_noblock` | `calib1.mod` without its Dynare.jl-only syntax (below) | the same `steady` error (4.0000, equation 2: -2) |
| `trend1_matlab` | `trend1.mod` without its Dynare.jl-only syntax, with a `steady_state_model` block (the values of its `histval` block) | runs (`stoch_simul(order=1, irf=0)`): steady state and decision rules |
| `trend1_noblock` | `trend1.mod` without its Dynare.jl-only syntax | the same `steady` error |

**`calib1.mod` and `trend1.mod` can't run in MATLAB Dynare 7.2 as written**: the 7.2 preprocessor rejects the
`nonstationary` option of `stoch_simul` ("syntax error, unexpected IDENTIFIER" at the option), and the driver it writes
for a `deterministic_trends` block fails ("Unrecognized field name "endogenous_names"": `strmatch('y',M_.endogenous_names,'exact')`).
Both are Dynare.jl syntax (neither is in the 7.2 manual). The `*_noblock` runs remove them.

So **MATLAB can't compute a steady state of this model numerically**: `steady(nocheck)` without a `steady_state_model`
block fails in MATLAB as in Dynare.jl (same message, same residuals). `nocheck` only skips the check of a block's
values. The Dynare.jl model files `calib1.mod` and `trend1.mod` relied on a former Dynare.jl meaning of `nocheck`
(before 2026-12-20, `steady(nocheck)` without a block skipped the solve and kept the start values, zeros here); they need
a `steady_state_model` block, as `calib1_matlab.mod` has.

`options_.steadystate.nocheck`, set by `steady(nocheck)`, persists: later evaluations of the block (`stoch_simul`,
the smoother) don't check it either.

## Dynare.jl twins (run by the test, not by MATLAB)

| File | Twin of | Difference |
|---|---|---|
| `calib1_jl.mod` | `calib1_matlab` | `observation_trends` written `deterministic_trends`: `DynareParser.jl` has no handler for `observation_trends` ("Unrecognized statement observation_trends"). With only observed variables in the block the two mean the same here |
| `calib1_jl_2obs.mod` | `calib1_matlab_2obs` | the same |
| `calib1_jl_orig.mod` | `calib1_matlab_2obs` | `calib1.mod` itself (Dynare.jl syntax: `deterministic_trends; y (g); ypot (g);`, `stoch_simul(..., nonstationary)`, no `diffuse_filter`) with the `steady_state_model` block of `calib1_matlab.mod`. Dynare.jl adds the trend to the unobserved `ypot` too: the expected `ypot` is MATLAB's plus MATLAB's trend of `y` |
| `trend1_jl_orig.mod` | `trend1_matlab` | `trend1.mod` itself with the `steady_state_model` block |

`trend1_matlab.mod`, `calib1_noblock.mod` and `trend1_noblock.mod` run unchanged in Dynare.jl; the `calib1_matlab*.mod` files don't (`observation_trends`).

## Conventions (MATLAB's, followed by Dynare.jl)

- The data are detrended as `y_t - ys - g * (first_obs + t - 1)` (`compute_trend_coefficients.m`): with `first_obs = 2`
  the trend of the first smoothed period is `2 g`. `oo_.Smoother.Trend.<var>` holds `g * (first_obs:first_obs+nobs-1)`
  for observed variables with a trend, zeros otherwise; `oo_.Smoother.TrendCoeffs` the coefficients (declaration order).
- `oo_.SmoothedVariables` and `oo_.UpdatedVariables` are levels: deviation + steady state, plus the trend for the
  observed variables with a trend (`store_smoother_results.m`); `ypot` (not observed) carries no trend.
- `oo_.SmoothedShocks.<e>(t)` is the shock that enters the state in period `t`.
- The initial variances of the diffuse filter come from `compute_Pinf_Pstar.m` (Schur decomposition of the transition
  matrix without its zero columns, unit roots first).

## Files

| File | What it is |
|---|---|
| `make_fixtures.m`, `run_matlab.sh`, `../_common/fx.m` | script, runner, helper |
| `fixtures_tm.csv` | ragged rows, no header: `run,object,variable,v1,...` (`%.17g`). Objects: `steady_state`, `ghx` and `ghu` (one row per variable, declaration order; columns: the state variables `ygap ypot`, the shocks `eg ep`), `eigval` (moduli), `SmoothedVariables`, `UpdatedVariables`, `SmoothedShocks`, `Smoother.Trend`, `Smoother.Constant`, `Smoother.Init_State`, `Smoother.TrendCoeffs`, `Smoother.SteadyState`, `Smoother.Init_State_Vector` |
| `fixtures_tm_info.csv` | `run,kind,name,value`: options as the code saw them (`steadystate_nocheck`, `lik_init`, `diffuse_filter`, `kalman_algo`, `first_obs`, `nobs`, `varobs`), state variables, sizes, errors, and the lines of Dynare's log about the steady state and the diffuse filter |
| `data.csv` | copy of `test/models/stochastic_trend_drift.mod/data.csv` |

## Results (Dynare.jl, 2026-12-21)

- `steady` without a block fails as in MATLAB (same message and residuals): `calib1_noblock`, `trend1_noblock`.
- `trend1_matlab` (unchanged): steady state and decision rules match.
- `calib1_jl` (one observed variable, multivariate diffuse smoother on both sides): smoothed and updated variables and
  smoothed shocks within 3.3e-15 of MATLAB.
- `calib1_jl_2obs`: smoothed and updated variables within 7.5e-15. **Known gap: the smoothed shocks of period 2 differ
  (0.93 for `eg`, 1.0 for `ep`; `@test_broken`)**: with more observed variables than unit roots `Finf` is singular and
  KalmanFilterTools' diffuse smoother takes its univariate step (`univariate_diffuse_smoother_step!`,
  `diffuse_kalman_smoother_coda!`, fork revision a8f919e), which computes `eta_t = Q R' r` in the diffuse periods with
  `r` after the observations of period `t` have been processed instead of `r_t`. The step without the `N` matrices
  also fails with a `DimensionMismatch` (`view(K0, :, i)` on a row-major `K0`); Dynare.jl asks for the smoothed state
  variances to take the other one. Both are to be fixed in KalmanFilterTools. Check of the diagnosis: Julia's shocks of
  period 2 equal its shocks of period 1 (which match MATLAB), e.g. `eg` -0.410909 in both, MATLAB 0.523455 in period 2.
- `calib1_jl_orig` (the Dynare.jl model with a block): as `calib1_jl_2obs`, with the same known gap; `trend1_jl_orig`:
  as `trend1_matlab`.
- `compute_Pinf_Pstar` is ported whole, but this model (two dynamic states, one unit root, three static variables)
  doesn't reach the Lyapunov recursion of the stable block, its 2x2 (complex pair) branch, nor the branch without
  static variables.
- `calib1_matlab.mod` unchanged: `@test_broken` until `observation_trends` has a handler in `DynareParser.jl`.
- Deliberate difference: with a unit root and no `diffuse_filter` option MATLAB's `calib_smoother` stops
  (`calib1_matlab_nodiffuse`: Blanchard-Kahn error); Dynare.jl uses the diffuse filter anyway (former Dynare.jl behaviour,
  kept).
