# `forecast` and `estimation(forecast=N)`: MATLAB Dynare 7.2 reference fixtures

Targets for the port of the `forecast` command (after `stoch_simul`) and of the `forecast` option of `estimation` (classical/mode path).
Models: fs2000 (`fs2000_common.inc` = `../fs2000_likelihood/fs2000_rho005.mod` without its estimation command; data
`../fs2000_likelihood/fs2000_data.csv`; mode file `../mode_file/fs2000_rho005_mode.mat`), Smets and Wouters (2007) (`../sw2007/`) and two
small models (`small_det.mod`, `small_initval.mod`). **No Julia test yet; these are its targets.**
MATLAB R2026a (26.1.0.3276743, Update 3), Dynare 7.2 (arm64), Apple M4 Mac mini, 2026-12-20; `./run_matlab.sh` (about 90 s of MATLAB;
MATLAB then crashes at exit with status 137: known, outputs complete). Each `.mod` ran unchanged in MATLAB Dynare (no inline MATLAB). To run a
`.mod` with Dynare.jl put the included/data/mode files of the other folders next to it (`run_matlab.sh` shows which).

## What the commands do (source: `matlab/+forecasts/run.m`, `stochastic_classical.m`, `estimation/dynare_estimation_1.m`)

`forecast` calls `forecasts.run(var_list, M_, options_, oo_, 'simul')`: it needs `oo_.dr` (a `stoch_simul` first, error otherwise), horizon
`options_.periods` (0 means 5), initial state `y0 = repmat(oo_.dr.ys, 1, maximum_lag)` **unless `M_.endo_histval` is non-empty** (then the `histval` block, in
levels; with `loglinear` logged). The forecast is `simult_(M_, options_, y0, oo_.dr, zeros(horizon, nexo), order)`: zero shocks, so `Mean` is the
deterministic path of the decision rule (at order 2 and 3 it drifts to the stochastic steady state; at order 1 it stays at `y0` converging to `ys`).
Confidence bands: at **order 1** analytic: `var_yf(h) = diag(ghx1 P(h-1) ghx1' + ghu1 Sigma_e ghu1')` recursion started from zero state uncertainty, half-width
`-norminv((1-conf_sig)/2) * sqrt(var)`, `HPDinf = Mean - hw`, `HPDsup = Mean + hw` (symmetric); measurement-error bands `HPDinf_ME`/`HPDsup_ME` (for
observables in the variable list, `M_.H` non-zero) add `diag(H)` to the variance. At **order > 1** by simulation: `options_.forecast_replic` (1000, not settable by the user)
replications, each with `exo_simul(:,i) = randn(nxs,horizon)' * chol(Sigma_e(i,i))` over the shocks with non-zero variance (filled row-wise so draws do not depend on the length),
`HPDinf/HPDsup = quantile(yf_simul, [(1-conf_sig)/2, 1-(1-conf_sig)/2], 3)` (MATLAB `quantile`, interpolating); the `_ME` bands add `randn(nvarobs,horizon+1)' * chol(H)` to the observables (simulated bands then are **not** symmetric).
With `varexo_det` (`M_.exo_det_nbr > 0`) `simult_varexo_det` is used (order > 2 and order 2 with pruning rejected); `Exogenous.<name>` stores the deterministic path.
`oo_.forecast.{Mean,HPDinf,HPDsup[,HPDinf_ME,HPDsup_ME],Exogenous}.<variable>` are `horizon x 1` (the initial point is dropped). Only the variables of the list are stored (all
original endogenous variables if none is given; auxiliary variables are not in `oo_.forecast`).

`estimation(..., forecast=N)` with `mh_replic=0` (the mode, or ML): after the classical smoother (`dynare_estimation_1.m` lines 190-216, 616), `forecasts.run(var_list_, ..., 'smoother', dataset_info)`: `y0` = the last `maximum_lag`
smoothed values (`oo_.SmoothedVariables`; constant/trend handled through `oo_.Smoother.Constant/Trend/TrendCoeffs`, prefilter through the data mean), horizon `options_.forecast`,
same bands (`options_.forecasts.conf_sig`, set by the estimation option `conf_sig`; default 0.9). The smoother is run even without the `smoother` option (`fs_est_fc` and `fs_est_fc_nosmoother` are identical, difference 0).
With `mh_replic>0` or `load_mh_file` the forecasts are computed per posterior draw inside `prior_posterior_statistics`: `oo_.forecast` is **not** set, `oo_.PointForecast` and `oo_.MeanForecast` are (field list below); not a fixture (random).

## Files

| File | What it is |
|---|---|
| `fs_fc`, `fs_fc_list`, `fs_fc_histval`, `fs_fc_me`, `fs_fc_order2`, `fs_fc_order2_me` | fs2000 at its calibration: `stoch_simul(order=1\|2, irf=0, nograph)` then `forecast(...)`. |
| `sw_fc` | SW2007 at the calibration of the file (`stoch_simul(order=1)`; `forecast(periods=8) y c pinf`). |
| `fs_est_fc`, `fs_est_fc_conf`, `fs_est_fc_nosmoother`, `sw_est_fc_default`, `sw_est_fc_original` | `estimation(mode_compute=0, mode_file=..., mh_replic=0, forecast=8)` (fs2000: `nobs=192`; SW2007: default and original set-up as in `../sw2007/`). |
| `fs_est_fc_mh` | `estimation(... mh_replic=200, mh_nblocks=1, forecast=4)`: only the field names/sizes are recorded (`forecast_checks.txt`). |
| `small_det`, `small_initval` | `varexo_det` model; initval-versus-steady-state test (see the surprises). |
| `make_fixtures.m`, `run_matlab.sh`, `../_common/fx.m` | script, runner, writer helper. |
| `make_fixtures_exodet.m`, `det2_common.inc`, `det2.mod`, `det2_short.mod`, `det2_noperiods.mod`, `det_xshock.mod`, `det_fwd.mod`, `det_bwd.mod`, `fixtures_exodet_dr.csv`, `fixtures_forecast_exodet*.csv` | the varexo_det fixtures (section below). |
| `fixtures_forecast.csv` | ragged rows, no header: `run,object,variable,v1,...,vT` (`object` = `Mean`, `HPDinf`, `HPDsup`, `HPDinf_ME`, `HPDsup_ME`, `Exogenous`; `%.17g`; T = number of forecast periods). 100 KB. |
| `fixtures_forecast_info.csv` | `run,kind,name,value`: `ys` (steady state `oo_.dr.ys` used), `histval` (`M_.endo_histval`, per variable), `option` (`conf_sig`, `forecast`, `periods`, `order`, `forecast_replic`, `nobs`), `H` (diagonal of `M_.H`), `field` (variables stored per object), `error`. |
| `fixtures_forecast_draws.csv` | the standard normal draws of the order-2 runs: `run,replication,v1...` (`randn(2,6)` column-major, 1000 rows per run), 0.5 MB. |
| `forecast_checks.txt` | replay check of the simulated bands (below) and the fields of `oo_.MeanForecast`/`oo_.PointForecast` of `fs_est_fc_mh`. |

## Replaying the simulated bands (order 2)

`fs_fc_order2` and `fs_fc_order2_me` set `set_dynare_seed(11)` just before `forecast`. `make_fixtures.m` reseeds, regenerates the draws exactly as `stochastic_classical.m` does
(`randn(nxs,horizon)` per replication, in order), recomputes `yf_simul` with `simult_` and the quantiles, and finds **max |difference| = 0** to `oo_.forecast.HPDinf/HPDsup`
(both runs; `forecast_checks.txt`). The stored draws are the target for a Julia replay: with the same standard normal draws `z`, `exo = z' * chol(Sigma_e)` for the shocks with non-zero variance, MATLAB's
`quantile` (sorted values at probabilities `(i-0.5)/n`, linear in between) must give the stored bands. `_ME` bands also use `randn(nvarobs, horizon+1)`
**drawn after all the shock draws** (the code draws them in a second loop, `nvarobs x (horizon+1)` per replication); those draws are not stored (`fs_fc_order2_me` has the `HPDinf_ME`/`HPDsup_ME` fixtures but the replay above only checks the non-ME bands); compare the ME bands statistically.

## Option table (manual 7.2; "fixture" = a run above)

| Option | Default | Fixture |
|---|---|---|
| `periods` | 5 | `fs_fc` (12), `fs_fc_list` (8), `fs_fc_order2` (6), `sw_fc` (8) |
| `conf_sig` | 0.90 | `fs_fc_list` (0.68), `fs_est_fc_conf` (0.5, estimation); default in all others |
| variable list | all original endogenous | `fs_fc_list` (3 variables; the stored values equal the all-variable run for `Mean`, the bands differ only through `conf_sig`) |
| `nograph`, `nodisplay`, `graph_format` | plots made | `nograph` everywhere; the others are plotting only |
| `histval` (initial point) | `ys` | `fs_fc_histval` (`k(0)=7, m(0)=1.05`; **all other states 0 in levels**, not the steady state) |
| `varexo_det` path | none | `small_det` (`Exogenous.tau` = 0.05 for 3 periods, then 0 = the steady state) |
| `stoch_simul(order=2)` (simulated bands) | analytic at order 1 | `fs_fc_order2`, `fs_fc_order2_me` |
| `stoch_simul(order=3)`, `pruning`, `loglinear` | | not run: same code path as order 2 (3: cubic `simult_`); `loglinear` (histval in levels, logged inside) documented only |
| measurement error bands | needs `H != 0` | `fs_fc_me` (analytic, `HPDinf_ME`), `fs_fc_order2_me` (simulated) |
| `estimation(forecast=N)` | 0 | `fs_est_fc` (N=8), `sw_est_fc_default`, `sw_est_fc_original` (8); `conf_sig` of the estimation: `fs_est_fc_conf` |
| `prefilter`, `first_obs`, `nobs`, `mh_replic>0`/`load_mh_file` | | `nobs=192` (fs2000) and the SW defaults only; prefilter and MH only documented |

## Surprises and manual-versus-code discrepancies

1. **The initial point without `histval` is the steady state `oo_.dr.ys`, not the `initval` values** (the manual says "the initial values are the one stated in `initval`"). `small_initval`
   has `initval; k=3; y=6;` and steady state k=10, y=20: the forecast `Mean` is constant at the steady state (20, 10), as `forecasts.run` uses `oo_.dr.ys` whenever `M_.endo_histval` is empty.
2. `histval`: states not given are **0 in levels** (as the manual says for stochastic simulations); `fs_fc_histval` sets two of the states and the forecast starts from the resulting far-from-steady-state point.
3. Order 1 bands are analytic and symmetric around `Mean`; order >= 2 bands are simulated (1000 draws, quantiles) and `Mean` is the zero-shock path, which differs from the order-1 mean (`fs_fc_order2` `y`: 0.58094 against 0.58077): the bands are not symmetric around it.
4. Auxiliary variables (e.g. `AUX_ENDO_LEAD_66` of fs2000) are not in `oo_.forecast`; `fs_est_fc*` store the 14 original variables.
5. After an MH run (`fs_est_fc_mh`) there is **no `oo_.forecast`** (the manual says it is set for ML or when no MH was run); `oo_.MeanForecast` and `oo_.PointForecast` have the sub-fields `Mean, Median, Var, deciles (9 x horizon), HPDinf, HPDsup, density (512 x 2 x horizon)`, each per variable (`horizon x 1` for the others).
6. `forecast` after `estimation` requires a `stoch_simul`-type `oo_.dr`: the estimation provides it (the SW rows use the estimated parameters, `sw_fc` the calibration: `sw_fc` forecasts are exactly 0 because the SW model is linear in deviations and starts at the steady state `ys = 0`).
7. `sw_est_fc_default` and `sw_est_fc_original` differ (different filter initialisation, hence different smoothed end point): `Mean` of `y` at period 1 is 8.69 and 11.94.
8. `forecast_replic` cannot be set from the `.mod` (the preprocessor rejects it); 1000 is hard-wired.
9. A pitfall when writing the `.mod` files: `estimation(...)` without `mh_replic=0` runs the default 20000-draw MH (and crashed the MATLAB parallel pool once); all runs here set `mh_replic=0` except `fs_est_fc_mh` (200 draws, `mh_nblocks=1`).

## varexo_det: stoch_simul's `ghud` and the forecast (`make_fixtures_exodet.m`, added 2026-12-21)

Same machine and versions as above (MATLAB R2026a, Dynare 7.2 arm64, Apple M4 Mac mini, 2026-12-21); `./run_matlab.sh make_fixtures_exodet`
(about 30 s of MATLAB). The fixtures of `make_fixtures.m` were not regenerated (`small_det`'s `oo_.forecast` stays in `fixtures_forecast.csv`).
Tolerance in `test_forecast.jl`: `|Δ| <= 1e-9 max(1, |MATLAB|)`, as the other cases.

| Run | What it covers |
|---|---|
| `small_det` | the manual's example scaled down: one varexo_det, no static variable, a unit root (`y`: roots 1 and 4; MATLAB's theoretical moments are NaN, not compared) |
| `det2` (`det2_common.inc`) | two varexo_det with a **non-zero steady state** (`initval`), static (`r`, `w`), purely forward (`pi`), predetermined (`k`) and both (`y`) variables; deterministic shocks in periods 1, 2, 3, 4 (`exo_det_length = 4`), forecast over 8 periods |
| `det2_short` | the same model, `forecast(periods=2, conf_sig=0.8) y w`: horizon shorter than the deterministic path (MATLAB's quirk 1 below changes the result) |
| `det2_noperiods` | the same model, `forecast(nograph);` without `periods`: horizon 5, the path starts with `maximum_lag + maximum_lead` = 2 rows at the steady state and grows with zeros (quirk 1: `g` is 0 in periods 2 and 4, `tau` in period 3) |
| `det_xshock` | a deterministic shock on the **stochastic** `e` in period 6 next to `tau` in periods 2 and 3: `exo_det_length = 6` (quirk 2) |
| `det_fwd`, `det_bwd` | purely forward and purely backward models: MATLAB's errors "var_exo_det not implemented for purely forward models" / "... purely backwards models" (`error,dynare` rows of the info file). Dynare.jl gives the second; it can't load a purely forward model at all (`UndefVarError: assemble_lead_lag_incidence_2`, with or without varexo_det), so `det_fwd` is `@test_broken` |

Files: `fixtures_exodet_dr.csv` (`run,object,index,values`: `order_var`, `state_var`, `ys`, `counts` = `nstatic npred nboth nfwrd`, `eigval_abs` (sorted moduli
of `oo_.dr.eigval`; `test_forecast.jl` compares them with Dynare.jl's `check` on det2, and the steady state of a `steady` on det2 with `ys`), `ghx` and `ghu` one row per
decision-rule row, `exo_det_length`, `ghud_<k>` one row per decision-rule row for each element `k` of the cell `oo_.dr.ghud`, `exo_det_steady_state`,
`exo_steady_state`, `var` = `oo_.var` one row per variable, `mean` = `oo_.mean`); `fixtures_forecast_exodet.csv` and `fixtures_forecast_exodet_info.csv`
(same formats as `fixtures_forecast.csv` and `fixtures_forecast_info.csv`, plus the kind `names`). `oo_.exo_det_simul` is not written: `forecasts.run`
builds it on its local copy of `oo_` (`oo_.forecast.Exogenous` has the path).

What MATLAB does (`stochastic_solver/stochastic_solvers.m`, `+forecasts/run.m`, `perfect-foresight-models/make_ex_.m`, `stochastic_solver/simult_varexo_det.m`):
`oo_.dr.ghud{1} = -M \ f_ud`, `ghud{k} = -(M \ f_1) ghud{k-1}(forward rows, :)` with `M = f_0 + [0, f_1 g_x, 0]`; at order 1 the mean forecast is
`y_t = ys + ghx (y_{t-1} - ys) + sum_{j=1}^{min(L+1-t, L)} ghud{j} (x_{t+j-1} - xss)`, `L = exo_det_length`; the bands are those of the stochastic shocks only.
Leads and lags of a varexo_det are rejected by the 7.2 preprocessor ("Exogenous deterministic variable tau cannot be given a lead or a lag"), so there is no such case.

Quirks of MATLAB's code, ported as they are:
1. `oo_.exo_det_simul` has `maximum_lag + periods + maximum_lead` rows at the steady state; a deterministic shock after the last row (`det2_short`: `periods = 2`,
   shock in period 4) **grows the matrix with zeros**, not with the steady state, so `g` is 0 instead of 0.1 in period 4 there, and `ghud{4}` applies the
   deviation -0.1 (`det2_short` `y` in period 1: 0.11506, `det2`: 0.11423). Rows after that are padded with the steady state only up to the horizon.
2. `exo_det_length` is the last period of **every** deterministic shock of the `shocks` blocks (the test `if M_.det_shocks(i).exo_id` is never false), including
   shocks on stochastic varexo (`det_xshock`; pydynare's DYNARE_BUGS.md #80). Without any deterministic shock `ghud` still has one element (the empty cell grows on assignment).
3. At order 2 MATLAB also computes `ghxud`, `ghuud`, `ghudud` (stoch_simul) and the forecast simulates at order 2 (ported 2026-12-23: `../varexo_det_order2`;
   MATLAB's order-2 forecast with a variable list mislabels the means, DYNARE_BUGS.md #368, not reproduced); with k_order_solver (order 3) MATLAB fails on varexo_det
   models (#959; Dynare.jl gives the same error). On a linear model `stoch_simul(order=2)` falls back to order 1 in MATLAB (zero Hessian) and `forecast`
   then stops; Dynare.jl does the same (case `small_det_o2` of `../varexo_det_order2`).

## Not covered / unverified

`forecast_type` shock decomposition of forecasts (see `../shock_decomposition/README.md`), `loglinear`, order 3, `prefilter=1`, `load_mh_file`, bands of the MH forecast objects (random). No Julia comparison made.
