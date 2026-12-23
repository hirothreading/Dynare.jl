# `varexo_det` at order 2: MATLAB Dynare 7.2 reference fixtures

Targets for the port of the second-order terms of the deterministic exogenous variables
(`stoch_simul(order=2)`: `oo_.dr.ghxud`, `ghuud`, `ghudud`) and of the order-2 `forecast` with them.
Order 1 is tested in `../forecast` (`small_det`, `det2*`, `det_xshock`).

MATLAB R2026a (26.1.0.3276743, Update 3), Dynare 7.2 (arm64, stock files: no fixture here runs OccBin or
an MCMC, so `../_common/use_stock_dynare72.m` is not needed), Apple M4 Mac mini, 2026-12-23;
`./run_matlab.sh` (about 3 minutes with MATLAB's start-up, measured 2026-12-23; MATLAB then crashes at exit with status 137, the known R2026a
exit crash: the outputs are complete, the last line of `run.log` is `make_fixtures: done`).
Julia: `test_varexo_det_order2.jl`. Tolerance `|Julia - MATLAB| <= 1e-9 max(1, |MATLAB|)` for every
number (decision rule, moments, forecast means, replayed bands). Largest gap on 2026-12-23: 7.5e-13
(`o2_aux` `ghxx`); the varexo_det terms: 5.0e-13.

## MATLAB sources

`stochastic_solver/stochastic_solvers.m` (block "exogenous deterministic variables": `ghud` at order 1,
`ghxud`, `ghuud`, `ghudud` when `local_order > 1`), `stochastic_solver/dyn_second_order_solver.m`,
`stochastic_solver/dyn_first_order_solver.m` (`dr.gx`, `dr.Gy`), `stochastic_solver/simult_varexo_det.m`
(local function `simulate_varexo_det_order_2`, simulated bands), `+forecasts/run.m`,
`perfect-foresight-models/make_ex_.m`, `stochastic_solver/stoch_simul.m` (zero-Hessian fallback, then
`options_ = options_old`), `stochastic_solver/k_order_pert.m`. `grep -rl` over `matlab/`: only
`stochastic_solvers.m` and `simult_varexo_det.m` read `ghxud`, `ghuud` or `ghudud`, so moments, IRFs
and simulations of `stoch_simul` ignore the deterministic exogenous variables at order 2 as at order 1.

## Runs

| Run | What it covers |
|---|---|
| `o2_det1` (`o2_common.inc`) | nonlinear growth model in logs; one varexo_det `g` with steady state 0.3 entering the resource constraint nonlinearly (`g*exp(y)^0.5`); static (`y`, `i`), predetermined (`k`), both (`a`), forward (`c`) variables; shocks in periods 1, 2 and 4 (`exo_det_length = 4`); `forecast(periods=6)` |
| `o2_det1_list` | the same, `forecast(periods=6) k c y` (variable list in another order than the declaration: #368 below) |
| `o2_det1_short` | the same, `forecast(periods=2, conf_sig=0.8)`: horizon shorter than the deterministic path |
| `o2_det1_pruning` | `stoch_simul(order=2, pruning)`: the decision rule (the same as `o2_det1`) and the pruned theoretical moments; `forecast` stops with MATLAB's error |
| `o2_det2` | two varexo_det (`g` and a capital-income tax `tau` in the Euler equation, both with a non-zero steady state); shocks in periods 1, 2 (`g`), 3, 5 (`tau`) and a deterministic shock on the stochastic `e` in period 7 (MATLAB counts it: `exo_det_length = 7`); the shock enters as `e*(1+tau)` (nonzero cross derivative of a shock and a varexo_det); `forecast(periods=8)` |
| `o2_aux` | `o2_det1` plus `z = 0.5 z(-1) + 0.2 z(-2) + 0.1 c(+2) + 0.05 g exp(y)`: two auxiliary variables (a lag and a lead of order 2) |
| `o2_noshock` | `o2_det1`'s model without any deterministic shock (`exo_det_length = 0`: one cell of `ghud`, `ghxud`, `ghuud`, `ghudud`); `forecast(periods=3)` |
| `o2_det1_o3`, `o2_det1_korder`, `o2_det1_o1_korder` | `order=3`, `order=2, k_order_solver`, `order=1, k_order_solver`: MATLAB's error |
| `small_det_o3` | the linear model at `order=3`: MATLAB falls back to order 1 (warning) and still calls `k_order_pert` (preprocessor's `k_order_solver` for order 3): the same error |
| `small_det_o2` | `../forecast/small_det.mod` (linear) at `order=2`: the zero-Hessian fallback |

Files: `make_fixtures.m`, `run_matlab.sh`, `../_common/fx.m`; `fixtures_dr.csv` (`run,object,index,values`:
`order_var`, `ys`, `counts` = `nstatic npred nboth nfwrd`, `exo_det_length`, `exo_det_steady_state`; `ghx`, `ghu`,
`ghxx`, `ghxu`, `ghuu` one row per decision-rule row, `ghs2`; `ghud_<k>`, `ghxud_<k>`, `ghuud_<k>` for each cell
and `ghudud_<j>_<i>` for each non-empty cell, one row per decision-rule row; `var` (`oo_.var`, one row per
variable) and `mean` (`oo_.mean`)), `fixtures_forecast.csv` (`run,object,variable,values`: `oo_.forecast`
`Mean`, `HPDinf`, `HPDsup`, `Exogenous`), `fixtures_info.csv` (`run,kind,name,value`: names; options
`order`, `pruning`, `periods`, `conf_sig`, `horizon`, `sim_horizon` (the simulated periods), `nxs`,
`forecast_replic`, `numel_<cell>`, `size_ghudud`; `field` (variables per object); `error` (stage
`stoch_simul` or `forecast`) and `warning` (`lastwarn`)), `fixtures_draws.csv` (the 1000 draws
`randn(nxs, sim_horizon)` per run, column-major), `forecast_checks.txt` (replay check, below).

## What MATLAB does

- **Decision rule.** At order 2 `stochastic_solvers.m` computes, after `ghud{k}` (as at order 1) and the
  second-order solution, `ghxud{k}` (states × varexo_det of period `t+k-1`), `ghuud{k}` (shocks ×
  varexo_det) and `ghudud{j,i}` (`j <= i`; the cells with `j > i` stay empty), `k, i = 1..max(1,
  exo_det_length)`, from `g2_reordered` (the Hessian over `[lagged states; current; leads of the
  forward-looking variables; exo; exo_det]`). `ghxx`, `ghxu`, `ghuu`, `ghs2` don't depend on the
  deterministic exogenous variables (`dyn_second_order_solver.m`: zero rows for them in `zx`, `zu`),
  but the Hessian is evaluated at their steady state.
- Two features of that code look like slips; they are kept (Dynare.jl reproduces them):
  1. the rows of the stochastic shocks in `zu` are **zero** (`dyn_second_order_solver.m` has an
     identity there): the cross derivative of the model in a shock and a varexo_det does not enter
     `ghuud`. In `o2_det2` (`a = rho a(-1) + e (1+tau)`) MATLAB's `ghuud{1}` is 0 in the row of `a`,
     where the derivative of the model is 1;
  2. in the `ghudud` loop the leads of `zudi` add `ghud{i-1}(kf,:)`; the `zudi` of the `ghxud` and
     `ghuud` loops and `zudj` of the `ghudud` loop don't.
- **Forecast** (`+forecasts/run.m`, `simult_varexo_det.m`). Order 2: the zero-shock path of
  `y = ys + ghs2/2 + ghx x + ghu u + (ghxx x⊗x + ghuu u⊗u)/2 + ghxu x⊗u + Σ_j [ghud{j} d_j + ghxud{j}
  x⊗d_j + ghuud{j} u⊗d_j + ghudud{j,j} d_j⊗d_j/2 + Σ_{k<j} ghudud{k,j} d_k⊗d_j]`; bands from
  `forecast_replic` (1000) simulations with `randn(nxs, sim_horizon)' * chol(Sigma_e)`, MATLAB's
  `quantile`. The simulations run over **`sim_horizon` = max(horizon, rows of the deterministic path
  minus `maximum_lag`)** periods: the path has at least `maximum_lag + periods + maximum_lead` rows
  (`make_ex_`), so `o2_det1` (periods 6) simulates 7 periods and `o2_det1_short` (periods 2, shock in
  period 4) 4; the draws are that long. Order 2 with `pruning` and order 3: errors
  "forecasts.run: forecasting with varexo_det does not support pruning." and "... order>2.".
- **#368 (pydynare's DYNARE_BUGS.md).** At order 2 `simult_varexo_det.m` returns all the endogenous
  variables (the order-1 branch selects `ivar`, the order-2 branch doesn't), and `forecasts.run` labels
  row `i` with the `i`-th listed variable: with `forecast k c y` MATLAB's `Mean.k` is the path of `y`
  (the first declared variable) and `Mean.y` that of `k`; the bands are right (they use `ivar`). The
  fixtures show it: `o2_det1_list` `Mean.k` equals `o2_det1` `Mean.y`. **Dynare.jl stores each
  variable's own path** (tested against `o2_det1`'s `Mean`); the comparison with MATLAB's mislabelled
  `Mean` is `@test_broken`.
- **#959.** `stoch_simul(order=3)` and `stoch_simul(order=1 or 2, k_order_solver)`, also on a linear model at order 3: `k_order_perturbation`
  (MEX) prints "Index exceeds the number of array elements. Index must not exceed 1." and `stoch_simul`
  stops with "k_order_pert was unable to compute the solution" (print_info, error 9). Dynare.jl raises
  an error with that text.
- **Linear model** (`small_det_o2`): `stoch_simul` warns "using order = 1 because Hessian is equal to
  zero" and solves at order 1 (`oo_.dr` has `ghud` only; moments NaN: unit root); `stoch_simul.m`
  restores `options_.order = 2`, so `forecast` simulates at order 2 with the first-order rule and stops
  with `Unrecognized field name "ghs2"`. Dynare.jl: the same fallback, and `forecast` raises its
  existing error for this case ("... MATLAB Dynare 7.2 stops here too ...").

## Replay of the simulated bands

`make_fixtures.m` reseeds (`set_dynare_seed(11)`, as the `.mod` files do before `forecast`), draws the
1000 `randn(nxs, sim_horizon)` and stores them; then reseeds and calls `simult_varexo_det` again with the
arguments of `forecasts.run`: max |difference| to `oo_.forecast`'s bands = 0 for every run
(`forecast_checks.txt`). The Julia test replays the stored draws through `Dynare.forecast_core`.

## Not covered

Measurement-error bands with varexo_det at order 2 (Dynare.jl raises an error), `histval` with
varexo_det, `loglinear` (error in both), the order-2 IRFs and simulations of `stoch_simul` (random;
a smoke test only).
