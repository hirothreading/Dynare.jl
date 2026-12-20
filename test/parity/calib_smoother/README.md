# `calib_smoother`: MATLAB Dynare 7.2 reference fixtures

Targets for the port of `calib_smoother` (smoother on a calibrated model, with and without OccBin). Models: fs2000 (`fs2000_common.inc`,
data `../fs2000_likelihood/fs2000_data.csv`), Smets and Wouters (2007) (`../sw2007/`, `usmodel_data.csv`) and NKM with OccBin
(`../occbin_nkm/NKM_common.inc`, `nkm_data.csv`). **No Julia test yet.** MATLAB R2026a (26.1.0.3276743, Update 3), Dynare 7.2 (arm64), Apple M4 Mac mini, 2026-12-20;
`./run_matlab.sh` (about 25 s of MATLAB). Each `.mod` ran unchanged in MATLAB Dynare.

## What the command does (source: `matlab/kalman/evaluate_smoother.m`, `kalman/DsgeSmoother.m`, `kalman/store_smoother_results.m`, `+occbin/DSGE_smoother.m`)

The preprocessor emits `options_.smoother = true` and calls `evaluate_smoother(options_.parameter_set, var_list_, M_, oo_, options_, bayestopt_, estim_params_)`.
`calibration` (the default) needs `oo_.dr` (`stoch_simul` first; "You must run 'stoch_simul' first." otherwise) and uses `M_.params` as they are (after an estimation, the estimated ones). Other sets
(`posterior_mode|mean|median`, `mle_mode`, `prior_mode|mean`) need `estimated_params`. `dynare_estimation_init` builds the dataset (`datafile`, `first_obs`, `nobs`, `prefilter`, ...), `DsgeSmoother` runs the Kalman filter and the Durbin-Koopman (or, with `smoother_redux`, the reduced-form) smoother on the first-order solution
(`kalman_algo`: see the manual and `DsgeSmoother.m` for the algorithms; fixtures for 2, 3, 4 only), and `store_smoother_results` writes
`oo_.SmoothedVariables.<var>` (levels = smoothed deviation + `oo_.Smoother.Constant.<var>`), `oo_.UpdatedVariables.<var>` (`a_{t|t}`, same constant), `oo_.SmoothedShocks.<shock>`, `oo_.SmoothedMeasurementErrors.<obs>` (with `H != 0`), `oo_.Smoother.{SteadyState, TrendCoeffs, Trend, Constant, Init_State, Init_State_Vector, Variance (with filter_covariance), State_uncertainty (smoothed_state_uncertainty)}`;
with `filtered_vars`: `oo_.FilteredVariables.<var>` (the one-step-ahead filtered state, `a_{t|t-1}`; the exact timing convention is as in `store_smoother_results.m` and is not checked here); with `filter_step_ahead=[...]`: `oo_.FilteredVariablesKStepAhead(k, var, T+k+1)` (**declaration order**; variable dimension all endogenous, levels), `...KStepAheadVariances` (with `filter_covariance`) and `...ShockDecomposition` (with `filter_decomposition`; dimension k x var x (shocks+initial+...) x T+k+1).
With OccBin (`options_.occbin.smoother.status`, see surprise 2) it calls `occbin.DSGE_smoother` (piecewise Kalman smoother; also stores `oo_.occbin.smoother.{regime_history, realtime_regime_history, error_flag, warning_flag}`) or, with `smoother_inversion_filter`, `occbin.IVF_posterior`
(inversion filter smoother; no `UpdatedVariables` values: NaN; no filtered variables).

## Files

| File | What it is |
|---|---|
| `fs_cs*.mod` (13) | fs2000 after `stoch_simul(order=1)`, `calib_smoother(datafile=..., OPTIONS) m P c e W R k d n l gy_obs gp_obs y dA`: plain (`fs_cs`), `filtered_vars, filter_step_ahead=[1:3]` (`fs_cs_filt`), `prefilter=1` (error), `first_obs=21, nobs=100` (`fs_cs_window`), `nobs=[21:100]` (error), `smoother_redux` (`fs_cs_redux`), `kalman_algo=2,3,4` (`fs_cs_ka2/3/4`), `parameter_set=prior_mean` / `prior_mode` (`estimated_params` block of fs2000 in the include), `filter_decomposition, filter_covariance` (`fs_cs_covdec`), `filter_initial_state` block with `k(0)=7, m(0)=1.05` (`fs_cs_initstate`). |
| `sw_cs`, `sw_cs_redux` | SW2007 (calibration = the values of the `.mod`), `first_obs=1, nobs=100`, `filtered_vars, filter_step_ahead=[1:2]` / `smoother_redux`. |
| `nkm_cs_pkf`, `nkm_cs_pkf_filt`, `nkm_cs_ivf`, `nkm_cs_linear` | NKM (`NKM_common.inc`, 3 observables, ZLB): `occbin_setup(likelihood_piecewise_kalman_filter)` + `stoch_simul` + `calib_smoother(datafile='nkm_data.csv', first_obs=1, nobs=120)` (`_filt`: with `filtered_vars, filter_step_ahead=[1:2]`); `occbin_setup(likelihood_inversion_filter, smoother_inversion_filter)` (`nkm_cs_ivf`); no `occbin_setup` (`nkm_cs_linear`; identical to `nkm_cs_pkf`, see surprise 2). |
| `make_fixtures.m`, `run_matlab.sh`, `../_common/fx.m` | script, runner (copies the data and include files), helper. |
| `fixtures_cs.csv` | ragged rows, no header: `run,object,variable,v1,...` (`%.17g`). Objects: `SmoothedVariables`, `UpdatedVariables`, `FilteredVariables` (selected variables: fs2000 `m k y gy_obs gp_obs`; SW `y c inve dy robs pinfobs`; NKM `c inom inomnot pi y yg`), `SmoothedShocks`, `SmoothedMeasurementErrors` (all shocks), `Smoother.Constant` (first value; the constant is constant in time: `Smoother.Constant.length` holds the length), `Smoother.SteadyState` and `Smoother.TrendCoeffs` (declaration order), `FilteredVariablesKStepAhead.step<k>`, `...KStepAheadVariances.step<k>.diag` (variances of the selected variables), `FilteredVariablesShockDecomposition.step<k>.component<j>` (variable 3 of the list: `y`; `fs_cs_covdec` only), and for OccBin `occbin.regime_history.regime_and_start`, `occbin.realtime_regime_history...` (period `t`'s regime of constraint 1, then its start period, 2T values). 1.38 MB. |
| `fixtures_cs_info.csv` | `run,kind,name,value`: options as seen by the code (`nobs`, `first_obs`, `prefilter`, `kalman_algo`, `smoother_redux`, `filtered_vars`, `filter_step_ahead`, `parameter_set`, `occbin_smoother_status`), sizes of every stored field (`size`), which `oo_` fields are present, binding periods of the OccBin runs, errors. |
| `cs_checks.txt` | dating check of the smoothed shocks (below). |

## Dating of the smoothed shocks (the target for the Dynare.jl bug in PORTING_STATUS.md)

`cs_checks.txt` checks, on the stored values, the state equation `s_t = ghx s_{t-1} + ghu eps_{t+lag}` (decision-rule order, `s` = smoothed deviation from the constant): the residual is 1e-15 to 1e-11 for **`lag = 0`**
(0.39 for lag +-1 in fs2000, 26 in SW2007). So in MATLAB `oo_.SmoothedShocks.<e>(t)` is the shock that **enters the state at `t`** (the same date as `oo_.SmoothedVariables(t)`): dating `t`, not `t-1` as in the Durbin and Koopman notation.
A Julia `calib_smoother` must reproduce `fs_cs`, `fs_cs_filt`, `sw_cs` shocks to this dating. Smoothed variables agree between algorithms (`smoother_redux`, `kalman_algo` 2, 3, 4 against the default: max difference 1.1e-16 for variables, 4e-17 for shocks in `y`, `e_a`).

## Option table (manual 7.2)

| Option | Default | Fixture |
|---|---|---|
| `datafile` | none (mandatory unless data are already loaded) | all |
| `filtered_vars` | off | `fs_cs_filt`, `sw_cs`, `nkm_cs_pkf_filt` |
| `filter_step_ahead=[a:b]` | none | `[1:3]` (fs), `[1:2]` (SW, NKM) |
| `prefilter` | 0 | `fs_cs_prefilter` = **error** ("inconsistent with the non-zero mean measurement equations", fs2000 has constants); `prefilter=1` is accepted only for demeaned models: no fixture |
| `parameter_set` | `calibration` | `calibration`, `prior_mean`, `prior_mode`; `posterior_*`, `mle_mode` need an estimation first (see `../smoother/`) |
| `loglinear` | off | documented only (the `.mod`s are not log-linear; `oo_.Smoother.loglinear` is stored) |
| `first_obs`, `nobs` | 1, all | `first_obs=21, nobs=100` (`fs_cs_window`: 100 periods), `sw_cs` (`nobs=100`), NKM 120. **`nobs=[a:b]` is rejected** (`fs_cs_nobs_range`: "A and B must be one element dates objects") although the manual shows the range form |
| `filter_decomposition` | off | `fs_cs_covdec` (only fs2000, `filter_step_ahead=[1:2]`) |
| `filter_covariance` | off | `fs_cs_covdec` (`Smoother.Variance`, `FilteredVariablesKStepAheadVariances`: sizes in info; diagonals of the K-step variances stored) |
| `smoother_redux` | off | `fs_cs_redux`, `sw_cs_redux` |
| `kalman_algo` | 0 | 2, 3, 4 (`fs_cs_ka*`); the results agree to 1e-16 |
| `diffuse_filter`, `diffuse_kalman_tol`, `use_univariate_smoother_if_singularity_is_detected`, `heteroskedastic_filter`, `xls_sheet`, `xls_range` | | documented only, no fixture |
| `filter_initial_state` block | steady state, unconditional variance | `fs_cs_initstate` (`k(0)=7, m(0)=1.05`: the smoothed `k` starts near 7 instead of 5.86; difference from `fs_cs` up to 1.2) |
| `occbin_setup(...)` before `calib_smoother` | | `nkm_cs_pkf`, `_filt`, `nkm_cs_ivf`, `nkm_cs_linear` |

## Surprises and discrepancies

1. `oo_.UpdatedVariables` is **not** the smoothed series: it is `a_{t|t}` (differs from the smoothed one by up to 0.06 in `k`, fs2000; 16 in SW `y`). Under the OccBin piecewise Kalman smoother `Updated` equals `Smoothed` for `inom` (2e-16) but differs for `c` (3.4e-3); under the inversion filter smoother it is **NaN everywhere** (`nkm_cs_ivf`).
2. **A model with an `occbin_constraints` block runs the OccBin smoother whether or not `occbin_setup` is called** (`options_.occbin.smoother.status = 1`): `nkm_cs_linear` (no `occbin_setup`) is identical to `nkm_cs_pkf` (difference 0, same regime history: binding in periods 41-68). The ordinary linear smoother on NKM is thus not available from the same `.mod`; use a copy without the block if needed. (Dynare.jl raises "calib_smoother with OccBin is not supported yet".)
3. The OccBin smoothers (`nkm_cs_pkf`, `nkm_cs_ivf`) agree on the smoothed variables of `inom, yg, pi` to 2e-16 but `inomnot` (the shadow rate) differs by 3.2e-3 and the shocks (`epsi`) by 1.6.
4. IVF: `FilteredVariables`, `Smoother.Init_State*` are absent (`absent` rows in the info file); piecewise Kalman: `Smoother.Init_State` present.
5. `prefilter=1` fails on fs2000 and `nobs=[a:b]` fails (see option table): MATLAB 7.2 behaviour, recorded as errors, not worked around.
6. `FilteredVariablesKStepAhead` has dimension `k x all-endogenous x (T+k+1)` in **declaration order** (the code reorders; first dimension index = position in `filter_step_ahead`).
7. Shock dating (see above) is `t`, matching the smoothed variable's date.

## Not covered / unverified

`posterior_*`/`mle_mode` parameter sets, `loglinear`, `diffuse_filter`, `heteroskedastic_filter`, missing observations, measurement errors (the smoother README in `../smoother/` covers estimation with them), `smoothed_state_uncertainty` (`State_uncertainty` not stored here), `kalman_algo=1` explicitly. No Julia comparison made.
