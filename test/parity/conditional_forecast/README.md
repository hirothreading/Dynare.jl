# `conditional_forecast_paths` + `conditional_forecast`: MATLAB Dynare 7.2 reference fixtures

Targets for the port of `conditional_forecast` (calibrated and estimated models). Models: fs2000 (`fs2000_common.inc`, data/mode file
from `../fs2000_likelihood/` and `../mode_file/`) and Smets and Wouters (2007) (`../sw2007/`). **No Julia test yet.** `plot_conditional_forecast` is only documented (below).
MATLAB R2026a (26.1.0.3276743, Update 3), Dynare 7.2 (arm64), Apple M4 Mac mini, 2026-12-20; `./run_matlab.sh` (10 s; MATLAB then exits
with status 0 here). Each `.mod` ran unchanged in MATLAB Dynare; the draws were recorded with a patched **copy** of `+conditional_forecasts/run.m`
(temporary folder only) in which the two `randn(ExoSize, periods)` calls are `cf_randn`, a `randn` that records its output; the stream is consumed exactly as before.

## What the command does (source: `matlab/+conditional_forecasts/run.m`, `get_shock_paths.m`)

1. **Starting point.** `parameter_set=calibration`: `y0 = ys` (or `M_.endo_histval` if a `histval` block exists, states not given are 0 in levels), initial state `InitState = y0 - ys` in decision-rule order,
   `trend = ys` repeated. Any other `parameter_set`: the parameters are set (`posterior_mode|mean|median`, `mle_mode`, `prior_mode|mean` or a vector), the smoother (`DsgeSmoother`, data from `makedataset(options_)`)
   is run and `InitState` is the last smoothed state; `trend` = steady state (+ trends of `observation_trends`); `prefilter` is rejected. `dynare_resolve` then gives `T`, `R` (first-order only, whatever the order).
2. **Constraints.** `conditional_forecast_paths` gives `constrained_paths_` (m x cL, `NaN` for periods not constrained of a variable) and `constrained_vars_` (declaration-order indices); the number of constrained variables must equal the number of `controlled_varexo`. Paths are in levels and are
   converted to deviations from `trend`.
3. **Simulation.** For replication `b = 1..replic`: `shocks = sQ * randn(nexo, periods)` (`sQ = sqrt(Sigma_e)`, or `chol(Sigma_e,'lower')` if correlated), the controlled shocks' rows zeroed, then `get_shock_paths`: for `t = 1..cL`
   the controlled shocks are `e = (mv R mu)^{-1} (path - mv T y_{t-1} - mv R shocks_t)` (for the finite entries only), `y_t = T y_{t-1} + R (mu e + shocks_t)`; for `t > cL` the free shocks only. The
   second loop (unconditional forecast) draws `randn` again and sets `cL = 0`. Draw order: all `replic` draws of the conditional loop, then all `replic` of the unconditional loop.
4. **Output** `oo_.conditional_forecast`: `cond.Mean.<var>`, `uncond.Mean.<var>` (means over replications, `periods+1` values: the first is the starting point), `cond.ci.<var>`, `uncond.ci.<var>` (2 x (periods+1): row 1 lower, row 2 upper),
   `controlled_exo_variables.Mean.<shock>` and `.ci.<shock>` (cL values: the mean/ci of the controlled shocks over replications), `instruments`, `controlled_variables`, `graph.title/fname`. **The confidence bounds are order statistics, not interpolated quantiles**:
   with `tt = (1-conf_sig)/2`, `t1 = max(1, round(replic*tt))`, `t2 = min(replic, round(replic*(1-tt)))`, `ci = [sorted(t1); sorted(t2)]` per period.
   A warning is printed when the constrained paths are missed by more than 1e-4. With every free shock controlled (`fs_cf_cal_two`) there is no randomness (`ci_lo = ci_hi = Mean` for the endogenous variables).

## Files

| File | What it is |
|---|---|
| `fs_cf_cal`, `fs_cf_cal_conf`, `fs_cf_cal_default`, `fs_cf_cal_two`, `fs_cf_cal_histval` | fs2000 at the calibration: `stoch_simul(order=1)`, `conditional_forecast_paths` (`gy_obs` = 0.01 for periods 1:3; `fs_cf_cal_two` also `gp_obs` = 0.02 for periods 1:2, with `controlled_varexo=(e_a, e_m)`), `set_dynare_seed(5)`, `conditional_forecast(parameter_set=calibration, controlled_varexo=(e_a), periods=10, replic=100, conf_sig=0.8)` and variants (`conf_sig=0.5`; `conf_sig` omitted; two constraints; `histval k(0)=7, m(0)=1.05`). |
| `fs_cf_est`, `fs_cf_est_calib` | fs2000 after `estimation(mode_file, mode_compute=0, smoother)`: `parameter_set=posterior_mode` with path `periods 1:3, 4:5; values 0.01, 0.0;` (two blocks), and `parameter_set=calibration` after estimation (+ `stoch_simul`). |
| `sw_cf_est`, `sw_cf_cal`, `sw_cf_est_two` | SW2007: `robs` = 1.5 for periods 1:4 controlled by `em` (`posterior_mode` with mode file; `calibration` after `stoch_simul`); two constraints (`robs` 1:4, `pinfobs` 1:2 by `em`, `epinf`); `periods=12, replic=50`. |
| `cf_randn.m`, `make_fixtures.m`, `run_matlab.sh`, `../_common/fx.m` | the recorder, the script, runner, helper. |
| `fixtures_cf.csv` | ragged rows, no header: `run,object,variable,v1,...` with objects `cond.Mean`, `cond.ci_lo`, `cond.ci_hi`, `uncond.Mean`, `uncond.ci_lo`, `uncond.ci_hi` (all endogenous variables, `periods+1` values) and `controlled_exo.Mean`, `.ci_lo`, `.ci_hi` (per controlled shock, cL values). 350 KB. |
| `fixtures_cf_info.csv` | `run,kind,name,value`: constrained variables (declaration indices) and paths (`NaN` = not constrained), options as passed (`periods`, `replic`, `conf_sig`, `parameter_set`, `controlled_varexo`), `instruments`, `controlled_variables`, `graph.title`. |
| `fixtures_cf_draws.csv` | the recorded standard normal draws, one row per replication and loop: `key,loop,replication,values` (`randn(nexo, periods)` column-major; loop 1 = conditional, 2 = unconditional); key `2x10x100` (fs2000), `2x8x50`, `7x12x50` (SW2007). 290 KB. |
| `cf_checks.txt` | constrained path reached (max difference 2.2e-16); same draws in all runs with the same key (checked); `set_dynare_seed(5)` reproduces the recorded draws (checked, all runs). |

Replaying: with the stored draws `z` (and `sQ`, `T`, `R`, `InitState`, `trend`), the loops above reproduce `Mean` and `ci`
(target: the fixture values). With the same seed the draws are identical in all runs of the same dimension, so the whole run is replayable in MATLAB; a Julia implementation must read the stored draws (different generators).

## Option table (manual 7.2)

| Option | Default | Fixture |
|---|---|---|
| `parameter_set` | none, mandatory | `calibration` (`fs_cf_cal*`, `sw_cf_cal`, `fs_cf_est_calib`), `posterior_mode` (`fs_cf_est`, `sw_cf_est*`); `posterior_mean/median`, `mle_mode`, `prior_mode/mean`, a vector: documented, not run (need MH, ML, or priors; code in `run.m`) |
| `controlled_varexo` | none, mandatory | one shock; two shocks (`fs_cf_cal_two`, `sw_cf_est_two`) |
| `periods` | 40 (when omitted in the call) | 10, 8, 12 (not run with the default: it would give 41 values) |
| `replic` | 5000 | 100, 50 |
| `conf_sig` | 0.8 in the code (when omitted the preprocessor does not pass it: `fs_cf_cal_default`, equal to `conf_sig=0.8`, difference 0) | 0.8, 0.5 (`fs_cf_cal_conf`: narrower bands) |
| `conditional_forecast_paths` block | | constant path; two blocks of periods (`1:3, 4:5`); two variables with different lengths (`NaN` padded) |
| `histval` | steady state | `fs_cf_cal_histval` (the cond mean starts at the histval point: `y` = 0 at period 0 since `y(0)` is not given) |
| `plot_conditional_forecast [periods=N] vars` | | only documented: needs `oo_.conditional_forecast.{cond,uncond}.{Mean,ci}`, `instruments`, `graph.title/fname`; stores nothing |

## Surprises and manual-versus-code discrepancies

1. **`oo_.conditional_forecast.controlled_variables` holds positions in decision-rule order** (`inv_order_var`), not declaration order as the manual says: for `gy_obs` (declared 11th) the fixture has 7 (`fs_cf_cal*`).
2. **Default `conf_sig` is 0.8** (manual: 0.80); `options_.conditional_forecast.conf_sig = 0.9` in `default_option_values.m` is never read by the command.
3. `ci` are order statistics (rounded ranks), not quantiles; the first column (period 0) holds the starting point, whose bounds are that point (all replications start there).
4. Controlled shocks with fewer constrained periods than others: the paths are `NaN` padded and `controlled_exo` has `cL` (the longest) columns for every instrument (`fs_cf_cal_two`, `sw_cf_est_two`: 3 and 4 values).
5. `fs_cf_est_calib` (`parameter_set=calibration` after estimation) uses the *current* `M_.params` (the estimated mode, set by the estimation), not the `.mod` calibration; it starts at `ys` or histval, not at the smoothed state, and differs from `fs_cf_cal` (max 1.03 in `y`).
6. `uncond.Mean` is a mean over random draws, not a deterministic path; `cond` and `uncond` use different draws (second loop).
7. `fs_cf_cal_histval`: states not set in `histval` are 0 in levels, so the conditional forecast starts far from the steady state (`y(0)=0`).
8. Constrained periods are matched to 2.2e-16 or better in all runs (the warning of the code was never triggered).

## Not covered / unverified

Parameter sets that need MH/ML/priors, `observation_trends`, `loglinear`, correlated shocks (Cholesky ordering warning), missing `controlled_varexo`/number mismatch errors. No Julia comparison made.
