# Historical shock decompositions: MATLAB Dynare 7.2 reference fixtures

Targets for the port of `shock_decomposition`, `realtime_shock_decomposition`, `initial_condition_decomposition`,
`squeeze_shock_decomposition` and the grouping step of `plot_shock_decomposition` (Phase 3, "commands used around
estimation"). Models: Smets and Wouters (2007) (`../sw2007/`: `sw2007_common.inc`, `usmodel_data.csv`, `usmodel_mode.mat`)
and fs2000 (`../fs2000_likelihood/fs2000_rho005.mod` without its estimation command = `fs2000_common.inc` here,
`../fs2000_likelihood/fs2000_data.csv`, `../mode_file/fs2000_rho005_mode.mat`). **There is no Julia test yet; these are its targets.**
The existing `../sw2007/fixtures_shock_decomposition.csv` (y only, original set-up) stays; the general case is here.

MATLAB R2026a (26.1.0.3276743, Update 3), Dynare 7.2 (arm64), Apple M4 Mac mini, 2026-12-20, `./run_matlab.sh` (batch mode,
temporary folder, 50 s of MATLAB for all 28 runs; MATLAB then segfaults at exit with status 137, outputs complete: known, see
`../occbin_nkm/README.md`). Dynare ran each `.mod` unchanged (no inline MATLAB); `run_matlab.sh` copies the SW2007 and fs2000 inputs
from the other folders (to run a `.mod` here with Dynare.jl, put `sw2007_common.inc`, `usmodel_data.csv`, `usmodel_mode.mat`,
`fs2000_data.csv` and `fs2000_rho005_mode.mat` next to it).

## What the commands do (source: `matlab/shock_decomposition/*.m`, 7.2)

**`shock_decomposition`** calls `evaluate_smoother(parameter_set, ...)` (smoother at the chosen parameter vector, all
endogenous variables stored whatever the variable list, `options_.nograph`), takes the smoothed shocks `epsilon(:,t)` and the smoothed
variables in deviation from the steady state, and rebuilds the path shock by shock with the decision rule: for period `i`,
`z(:,k,i) = ghx(inv_order_var,:) * [lagged z(:,k,...) of the states] + ghu(:,k) * epsilon(k,i)` (the second term only for
`i > init_state`), column `nshocks+1` (`initial_values`) is `smoothed - sum of the shock columns`, column `nshocks+2` is the
smoothed variable (deviation from the steady state, `oo_.dr.ys`). The first-order (linear) decision rule only; contributions add up.
Result `oo_.shock_decomposition` (variables x (shocks, initial_values, smoothed) x periods, all `M_.endo_names` in declaration order, shocks in
`M_.exo_names` order) and `oo_.shock_decomposition_info.parameter_set`. `with_epilogue` appends the epilogue variables as extra rows
(function of `z + steady state`, residual redistributed in proportion to the absolute contributions) and stores
`shock_decomposition_info.epilogue_steady_state`. `forecast_type=unconditional|conditional` extends the sample with `oo_.forecast` /
`oo_.MeanForecast` / `oo_.conditional_forecast` (stored in `oo_.forecast_shock_decomposition.<type>`; **not** covered here:
it needs the forecast commands, see `../forecast/`, `../conditional_forecast/`). Plotting happens only if `nograph` is absent.

**`realtime_shock_decomposition`** repeats the smoother for every terminal period `j = presample+1 ... nobs` (`options_.nobs=j`), where
`presample = min(max(1, estimation presample - 1), max(1, command presample))`, with an unset command `presample` (`NaN`) counting as 1: so it is 1 unless the command raises it, and the estimation `presample - 1` caps it (see discrepancies).
For each `j` it builds the shock decomposition `z` of periods `1..j` (plus `forecast` extra periods with the shocks set to zero) and keeps:
`realtime_shock_decomposition.pool(:,:,j) = z(:,:,j)` (the last period of each vintage; the first vintage fills periods `1..presample+1`),
`conditional_shock_decomposition.pool(:,:,j)` = the one-step decomposition of the Kalman update `Y(j|j) - Y(j|j-1)` (smoothed value at `j`,
contribution of the period-`j` shocks only), and with `forecast>0` the forecast decompositions `realtime_forecast_shock_decomposition`
(`pool(:,:,j+1)` = `z(:,:,gend+1)`, size `nobs+1`) and `realtime_conditional_shock_decomposition.time_<j-forecast>` (difference between the
realtime decomposition and the forecast decomposition made `forecast` periods earlier). `save_realtime=[...]` keeps the whole
vintage `time_<j>` in `oo_.realtime_shock_decomposition` (size `j+forecast`), `oo_.conditional_shock_decomposition.time_<j-forecast>` and
`oo_.realtime_forecast_shock_decomposition.time_<j>` (size `forecast+1`). `fast_realtime=v` runs the smoother only on the vintages in `v` and
for the other vintages truncates the nearest later smoother (so the numbers differ from the exact realtime ones, see below).
Needs `options_.nobs` set (error otherwise).

**`initial_condition_decomposition`** is the same recursion with the endogenous variables themselves as the "shocks" of period 1:
`oo_.initval_decomposition` is variables x (n endogenous contributions of the smoothed initial values of period 1, `shocks`, `smoothed`) x periods
with `z(i,i,1)=smoothed(i,1)` and `shocks = smoothed - sum`. **`squeeze_shock_decomposition`** keeps only the rows (variables) of the list (and of the
variables already plotted with `plot_shock_decomposition`: `oo_.plot_shock_decomposition_info.i_var`) in every decomposition stored in `oo_` and
records `oo_.shock_decomposition_info.i_var` (indices into `M_.endo_names`, plus epilogue names with `with_epilogue`).
**Shock groups** (`shock_groups` block, `use_shock_groups=NAME`) are a *plotting* device: `oo_.shock_decomposition` is unchanged (checked,
`sw_sd_groups` equals `sw_sd_nobs60`); `M_.shock_groups.<name>.groupK.{label,shocks}` holds the groups and `make_the_groups` (inside
`plot_shock_decomposition.m`) sums the member columns, puts the remaining shocks plus the initial values in column `Others + Initial Values`
and keeps `smoothed` last. `plot_shock_decomposition` stores nothing but `oo_.plot_shock_decomposition_info.i_var` (the variables of the
call, unique, ordered as given) and writes figures; it needs `oo_.shock_decomposition` (or the realtime pools with `realtime=1|2|3`, `vintage=k`)
and `M_.shock_groups`, `M_.init2shocks`, `options_.initial_date`-type information; it is only documented here.

## Files

| File | What it is |
|---|---|
| `sw_*.mod`, `fs_*.mod` | 28 models, one command each (table below). SW2007: `@#include "sw2007_common.inc"`, the estimation command of `../sw2007/sw2007_original.mod` (`presample=4, lik_init=2, prefilter=0`) or `sw2007_default.mod` (Dynare's default filter), `mode_compute=0, mode_file=usmodel_mode`, then the command. fs2000: `@#include "fs2000_common.inc"`, `estimation(datafile='fs2000_data.csv', nobs=192, mode_compute=0, mode_file=fs2000_rho005_mode, smoother, consider_all_endogenous)`. |
| `fs2000_common.inc` | fs2000 model, steady state, shocks, `estimated_params`, `varobs` (nothing else). |
| `make_fixtures.m`, `run_matlab.sh`, `../_common/fx.m` | The script, the runner, a 20-line writer helper. |
| `fixtures_sd_values.csv` | **Ragged rows, no header**: `run,object,variable,component,v1,...,vT` (values `%.17g`, T = number of periods of the array). Two `#` header lines. `object` is the field of `oo_` (`shock_decomposition`, `realtime_shock_decomposition.pool`, `...time_34`, `initval_decomposition`, `derived_groups.<name>` ...); rows with `object` ending `.sum_over_time` are a one-value fingerprint (sum over periods) of **every** variable x component of the full array of that object. |
| `fixtures_sd_labels.csv` | `run,kind,index,name,value`: `endo`/`exo`/`epilogue` (the order of the array dimensions), `size` of every array stored, `option` (`options_.shock_decomp.*`, `first_obs`, `nobs`, `presample`, `parameter_set` after the run), `info` (`oo_.shock_decomposition_info.*`, `plot_shock_decomposition_info.i_var`, the epilogue steady state), `group`/`member` (`M_.shock_groups`), `error` (the run failed: `fs_sd_prefilter`). |
| `sd_checks.txt` | Per array: size and `max |smoothed - sum of the other columns|` over all rows and periods (7.1e-15 at most). |

Component names in the values file are the shock names (`ea eb eg eqs em epinf ew` for SW2007, `e_a e_m` for fs2000), `initial_values`, `smoothed`;
for `initval_decomposition` the endogenous names, `shocks`, `smoothed`. Variables thinned (size, under 2 MB in all): SW2007: 10 of 40
(`dy dc dinve labobs pinfobs dw robs y c inve`) in `sw_sd_original`, `y c` in most variants; fs2000: 8 of 15 in `fs_sd`, `y` in most; and the
fingerprint rows cover all variables. The first 60 (SW2007) or 192 (fs2000) periods are the data periods of the run (`first_obs`, `nobs`).

## Runs

| Run | Command | What it exercises |
|---|---|---|
| `sw_sd_original`, `sw_sd_default` | `shock_decomposition(nograph);` / `... y c inve pinf;` | all 230 periods, original and default set-up (they differ: default filter initialisation; max difference of `y` 3.4) |
| `sw_sd_nobs60`, `sw_sd_window`, `sw_sd_init_state` | `(parameter_set=posterior_mode, first_obs=1, nobs=60)`, `(first_obs=51, nobs=60)`, `(..., init_state=1)` | the sample options of the command re-run the smoother on the window (the data window starts at `first_obs`); `init_state=1` changes every column (up to 1.4) |
| `sw_sd_calibration`, `fs_sd_calibration`, `fs_sd_prior_mean` | `(parameter_set=calibration, datafile=..., first_obs=1, nobs=60 or 100)` | no estimation in the file; `calibration` = the `.mod` values, `prior_mean` = the means of `estimated_params` (fs2000; 16 rows: one auxiliary variable more than after estimation) |
| `sw_sd_groups`, `sw_sd_groups_default`, `fs_sd_groups` | `shock_groups` blocks (named, and unnamed = `default`) + `use_shock_groups` | `M_.shock_groups`; `derived_groups.<name>` rows are **computed by `make_fixtures.m` following `make_the_groups`** (the group matrix is not stored in `oo_`): groups, `Others + Initial Values`, `smoothed` |
| `sw_sd_squeeze`, `sw_sd_squeeze_list`, `fs_squeeze` | `plot_shock_decomposition(nograph) y c; squeeze_shock_decomposition;` / `squeeze_shock_decomposition y pinf;` | 2 rows left, `i_var` = plotted indices (27 25) or the list (27 29); the rows equal the full ones (difference 0) |
| `sw_icd`, `fs_icd` | `initial_condition_decomposition(nodisplay) y c;` (estimation with `nobs=60` for SW2007) | `oo_.initval_decomposition` 40x42x60 / 15x17x192 |
| `sw_rt`, `sw_rt_presample`, `sw_rt_fast`, `sw_rt_noforecast`, `fs_rt`, `fs_rt_fast` | `realtime_shock_decomposition(nobs=40, forecast=4, save_realtime=[34 40])`, `presample=2`, `fast_realtime=[30:40]`, no forecast; fs2000 `nobs=60, save_realtime=[40 60]` | all four realtime objects; `time_34` has 38 periods (34 + forecast), conditional and forecast vintages 5, `pool` 44 / 40 / 41 |
| `fs_sd`, `fs_sd_list`, `fs_sd_window` | all variables / `y gy_obs` / `first_obs=31, nobs=100` | the variable list only matters for plotting: `fs_sd_list` equals `fs_sd` (difference 0) |
| `fs_sd_epilogue` | `epilogue; ly = log(y); lc = log(c); end;` + `shock_decomposition(with_epilogue, nograph)` | 17 rows (2 epilogue variables), `epilogue_steady_state` in labels |
| `fs_sd_prefilter` | `shock_decomposition(prefilter=1)` | **error**: `The option "prefilter" is inconsistent with the non-zero mean measurement equations in the model.` (recorded as an `error` row) |

## Option tables (Dynare 7.2 manual; "fixture" = a run above)

`shock_decomposition`: `parameter_set` (default `posterior_mean` if MH ran, `mle_mode` if ML, else `posterior_mode`; code order the same): `posterior_mode`
(all estimated runs), `calibration` (`sw_sd_calibration`), `prior_mean` (`fs_sd_prior_mean`); `prior_mode`, `posterior_mean`, `posterior_median`,
`mle_mode` not covered (they need an MH run or ML; documented only). `datafile` (calibration runs), `first_obs`, `nobs` (windows), `init_state` (default 0; `sw_sd_init_state`),
`use_shock_groups` (groups runs; no effect on `oo_`), `with_epilogue` (default off; `fs_sd_epilogue`; the preprocessor rejects it without an `epilogue` block),
`nograph` (all runs), `forecast_type` (default none; not covered). `prefilter` (default 0; errors on fs2000, not usable here), `loglinear`, `diffuse_kalman_tol`, `diffuse_filter`, `kalman_algo`, `kalman_tol`,
`use_univariate_filters_if_singularity_is_detected`, `xls_sheet`, `xls_range` (read by `evaluate_smoother` through `options_`; documented only, no fixture),
`colormap` (plotting only).

`realtime_shock_decomposition`: `parameter_set`, `first_obs`, `nobs` (`nobs` required; `sw_rt*`), `presample` (default: effectively 1, see surprise 2; `sw_rt_presample`), `forecast` (default 0; 4 in `sw_rt*`; 0 in `sw_rt_noforecast`),
`save_realtime` (default 0; `[34 40]`), `fast_realtime` (default 0 = off; `[30:40]` in `sw_rt_fast`), `with_epilogue` (formulas in the code, not run), `datafile`,
`use_shock_groups`, `colormap`, `nograph`, `kalman_algo`, `kalman_tol` (documented only). **`vintage`** appears in the manual text of the command but the preprocessor
rejects it (`syntax error, unexpected VINTAGE`); it exists for `plot_shock_decomposition`.

`initial_condition_decomposition`: the preprocessor accepts only the plotting options (`colormap`, `nodisplay`, `graph_format`, `detail_plot`, `steadystate`, `type`, `fig_name`, `write_xls`, `plot_init_date`, `plot_end_date`, `diff`,
`flip`, `max_nrows`); `parameter_set`, `first_obs`, `nobs`, `use_shock_groups`, `init2shocks` and `nograph` are **not** accepted (syntax errors; the command always plots), the command uses `options_` of the estimation (the sample of
`estimation`; posterior mode by default). `with_epilogue` default = that of `shock_decomposition`. Fixtures: `sw_icd`, `fs_icd` (default options). `squeeze_shock_decomposition`: optional variable list; `sw_sd_squeeze*`, `fs_squeeze`.
`plot_shock_decomposition`: only documented: it needs `oo_.shock_decomposition` (or the realtime pools/vintages, `realtime=1|2|3`, `vintage=k`), `M_.shock_groups`/`M_.init2shocks` for `use_shock_groups`/`init2shocks`, `options_.initial_date`, the steady state (`steadystate`), and
`M_.endo_names_tex`; options are reset to their defaults at every call (manual and `set_default_plot_shock_decomposition_options.m` agree).

## Manual versus code, and surprises

1. **`oo_.conditional_shock_decomposition.pool`**, not `oo_.realtime_conditional_shock_decomposition.pool` as the manual says: the code stores the pooled one-step conditional
   decomposition (periods `presample+1..nobs`, size `nobs`) in `conditional_shock_decomposition.pool`; `realtime_conditional_shock_decomposition` has only `time_<j-forecast>` fields, and only for vintages in `save_realtime` with
   `j-forecast > presample` (and the last `forecast-1` ones). `realtime_forecast_shock_decomposition.pool` has `nobs+1` periods, filled at `j+1`.
2. **`presample` of the command is capped by the estimation `presample`, and its default is effectively 1**: the effective value is `min(max(1, estimation presample - 1), max(1, command presample))` with the unset option (`NaN`) counting as 1 (`max(1,NaN)=1`). So with the original estimation (`presample=4`) `sw_rt` starts at vintage 2 (effective presample 1), `sw_rt_presample` (`presample=2`) at vintage 3 (the pool differs in periods 1-2, max difference of `y` 2.1); `presample=10` would give 3, and with a default estimation (`presample=0`) the command's `presample` has no effect.
3. `fast_realtime` is an approximation: `sw_rt_fast` differs from `sw_rt` for the vintages before `min(fast_realtime)` (and elsewhere through the first periods; `y` max difference 3.9 in `smoothed`).
4. In `init_state=1` the period-1 shock contributions are zero by construction (`i > init_state`), so `initial_values` absorbs period 1.
5. Realtime pool, first rows: periods `1..presample+1` come from the first vintage (`init` branch); the first `presample+1` entries of the forecast pool and `presample` of the conditional pool are zeros (not preallocated by vintage).
6. `with_epilogue` errors in the preprocessor if there is no `epilogue` block; epilogue variables cannot be in the variable list of the command (`Variable ly is not one of {endogenous}`).
7. `shock_decomposition(prefilter=1)` fails on fs2000 (non-zero mean measurement equations): the option cannot be used on models with trends/means in the measurement equations.
8. `plot_shock_decomposition` modifies `M_.shock_groups.<name>` (adds an `Others` group) inside the call; this does not reach the caller's `M_` here (`nograph` runs store the groups as defined).
9. The size bookkeeping of the initial-condition array is `endo_nbr x (endo_nbr+2) x T`: the columns are endogenous variables (including auxiliary ones), so the fs2000 array has 15 + 2 columns.

## Unverified

Nothing is compared with Dynare.jl (no Julia run). Not covered by any fixture: `forecast_type`, `with_epilogue` for the realtime command, `diffuse_filter`, `kalman_algo`, `loglinear`, posterior-mean/median parameter sets (need MH).
