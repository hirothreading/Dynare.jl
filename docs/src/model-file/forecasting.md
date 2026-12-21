## Forecasting

### forecast

*Command*: `forecast [VARIABLE_NAME...];`
*Command*: `forecast (OPTIONS...) [VARIABLE_NAME...];`

Computes an unconditional forecast after `stoch_simul` (or after an
`estimation`, with its first-order decision rule), as MATLAB Dynare 7.2
(`matlab/+forecasts/run.m`, parity test `test/parity/forecast`). The
forecast starts at the steady state of the decision rule, or at the
values of a `histval` block (variables it does not set are 0 in levels);
as in MATLAB's code (not its manual), the `initval` values are not used.
The mean forecast is the path of the decision rule with zero shocks. At
order 1 the bands are analytic (`HPDinf`, `HPDsup`, symmetric around the
mean; with measurement errors on observed variables also `HPDinf_ME`,
`HPDsup_ME`); at orders 2 and 3 they come from 1000 simulations (MATLAB's
interpolated quantiles), with Julia's random numbers (see
`set_dynare_seed`).

*Options*

- `periods = INTEGER`: number of periods of the forecast. Default: 5.
- `conf_sig = DOUBLE`: probability of the bands. Default: 0.90.
- `nograph`, `nodisplay`, `graph_format = FORMAT`: graphs (saved in
  `<model>/graphs/forecast_<k>.<format>`).

With deterministic exogenous variables (`varexo_det`, order 1 only): their
path is the steady state (`initval`) with the values of the `shocks`
block, built as MATLAB's `make_ex_.m` does; the mean forecast adds their
anticipated effect through the decision rule's `ghud` (MATLAB's
`simult_varexo_det.m`), the bands are those of the stochastic shocks, and
`Exogenous` holds the path of each deterministic exogenous variable.
`varexo_det` at order 2 or 3, or after an `estimation`, raises an error.

*Output*: `Dynare.forecast_results(context)`, MATLAB's `oo_.forecast`:
for each variable of the list (all original endogenous variables by
default) `Mean`, `HPDinf`, `HPDsup` (and `HPDinf_ME`, `HPDsup_ME`), and
`Exogenous` for the deterministic exogenous variables, the forecast
periods only. The mean path with its initial point is also in
`context.results.model_results[1].forecast` (accessor `forecast`).

The `forecast = INTEGER` option of `estimation` (with `conf_sig`)
forecasts from the last smoothed values of the classical smoother at the
mode (MATLAB's `'smoother'` task); the results are stored the same way.
After an MCMC MATLAB forecasts for each posterior draw
(`oo_.PointForecast`, `oo_.MeanForecast`): not ported yet, the estimation
raises an error.

### conditional_forecast_paths, conditional_forecast, plot_conditional_forecast

*Block*: `conditional_forecast_paths ;`

Gives the constrained paths (in levels) of some endogenous variables, as
in MATLAB Dynare (`var`, `periods`, `values`).

*Command*: `conditional_forecast (OPTIONS...);`

As MATLAB Dynare 7.2 (`matlab/+conditional_forecasts/run.m`, parity test
`test/parity/conditional_forecast`): forecasts in which the constrained
variables follow their paths, the controlled shocks being set to achieve
this and the other shocks drawn at random, and the same forecasts without
the constraints (controlled shocks at 0); first-order decision rule. With
`parameter_set = calibration` the forecast starts at the steady state (or
the `histval` values); with an estimated parameter set it starts at the
last smoothed state of the estimation's data.

*Options*

- `parameter_set = calibration | posterior_mode | posterior_mean |
  posterior_median | prior_mode | prior_mean`. `mle_mode` raises an
  error. Default: `posterior_mode` after an estimation.
- `controlled_varexo = (VARIABLE_NAME...)`: one shock per constrained
  variable.
- `periods = INTEGER`: Default: 40.
- `replic = INTEGER`: Default: 5000.
- `conf_sig = DOUBLE`: Default: 0.8 (MATLAB's code). The bands are order
  statistics of the replications.

*Output*: `Dynare.conditional_forecast_results(context)`, MATLAB's
`oo_.conditional_forecast` (`cond_mean`, `cond_ci`, `uncond_mean`,
`uncond_ci` for every endogenous variable, `periods + 1` values starting
with the initial point; `controlled_exo_mean`, `controlled_exo_ci`;
`instruments`; `controlled_variables` in decision-rule order, as MATLAB).

*Command*: `plot_conditional_forecast [(periods = INTEGER)] VARIABLE_NAME...;`

Plots the conditional and unconditional forecasts of the variables, in
`<model>/graphs/Conditional_forecast_<title>_<variable>.png`.

### Julia functions

```@docs
forecasting!
```

```@docs
recursive_forecasting!
```