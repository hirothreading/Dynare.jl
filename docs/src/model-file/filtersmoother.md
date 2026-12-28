From a statistical point of view, DSGE models are unobserved
components models: only a few variables are observed. Filtering or
smoothing provide estimate of the unobserved variables given the
observations.

The model is put in state space form
```math
\begin{align*}
y^o_t &= M s_t + N\epsilon_t\\
s_t &= Ts_{t-1} + R\eta_t
\end{align*}
```
where $$y^o_t$$ represents observed variable at period `t`. The coefficient matrices of the transition equation, `T` and `R` are provided by the solution of the linear(-isze) rational expectation model. $$\epsilon_t$$ are possible measurement errors and $$\eta_t$$ the structural shocks. Most often matrix `M` is a selection matrix.

Filtering provides estimates conditional only on past observations:
```math
\mathbb{E}(y^{no}_t|Y^o_{t-1})
```
where $$y^{no}_t$$ are unobserved variables at period `t` and
$$Y^o_{t-1}$$ represent the set observations until period `t-1` included.

Smoothing provides estimates of unobserved variables conditional on
the entire sample of observations:
```math
\mathbb{E}(y^{no}_t|Y^o_T)
```
where $$Y^o_T$$ represents the all observations in the sample.

### Dynare command

#### varobs

Observed variables are declared with the `varobs` command

*Command*: `varobs VARIABLE_NAME...;`

This command lists the name of observed endogenous variables for the
estimation procedure. These variables must be available in the data file
(see `estimation_cmd <estim-comm>`).

Alternatively, this command is also used in conjunction with the
`partial_information` option of `stoch_simul`, for declaring the set of
observed variables when solving the model under partial information.

Only one instance of `varobs` is allowed in a model file. If one needs
to declare observed variables in a loop, the macro processor can be used
as shown in the second example below.

##### Example

```
     varobs C y rr;
```

#### observation\_trends

It is possible to declare a deterministic linear trend that is removed for the computations and added back in the results

*Block*: `observation_trends ;`

This block specifies linear trends for observed variables as functions
of model parameters. In case the `loglinear` option is used, this
corresponds to a linear trend in the logged observables, i.e. an
exponential trend in the level of the observables.

Each line inside of the block should be of the form:

```
    VARIABLE_NAME(EXPRESSION);
```

In most cases, variables shouldn't be centered when `observation_trends`
is used.

##### Example

```
     observation_trends;
     Y (eta);
     P (mu/eta);
     end;
```

#### calib\_smoother

This command triggers the computation of the filter and smoother for calibrated models

*Command*: `calib_smoother [VARIABLE_NAME]...;` 

*Command*: `calib_smoother (OPTIONS...)[VARIABLE_NAME]...;`

This command computes the smoothed variables (and possible the filtered
variables) on a calibrated model.

A datafile must be provided, and the observable variables declared with
`varobs`. The smoother is based on a first-order approximation of the
model. It is the smoother of the `estimation` command (MATLAB Dynare
7.2's `evaluate_smoother.m`), at the calibrated parameters or at those of
`parameter_set`; the parameters of the model are not changed. With an
`occbin_constraints` block, the OccBin smoother runs (the piecewise
Kalman smoother, or the inversion filter with
`occbin_setup(smoother_inversion_filter)`), whether or not `occbin_setup`
was called, as in MATLAB Dynare.

The results are stored as those of the estimation smoother:
`context.results.model_results[1].estimation.smoother` (smoothed,
updated and filtered variables, k-step ahead forecasts, smoothed shocks
and measurement errors; MATLAB's `oo_.SmoothedVariables`,
`oo_.UpdatedVariables`, `oo_.FilteredVariables`,
`oo_.FilteredVariablesKStepAhead`, `oo_.SmoothedShocks`),
`context.results.model_results[1].smoother` (smoothed variables and
shocks), `context.results.model_results[1].estimation.calib_smoother`
(MATLAB's `oo_.Smoother` fields and the options of the run) and, with
OccBin, `context.results.model_results[1].occbin.smoother`. The smoothed
shock of period `t` is the shock that moves the state from `t-1` to `t`,
as in MATLAB Dynare. The variable list only selects variables for
MATLAB's graphs: all variables are stored, and Dynare.jl draws no
smoother graphs.

*Options*

- `datafile = FILENAME`: file containing the observations (CSV or MAT).
- `first_obs = INTEGER`: first observation (a row of the data file).
- `nobs = INTEGER`: number of observations (the range form `[A:B]` is
  rejected, as by MATLAB Dynare 7.2).
- `parameter_set = calibration | prior_mode | prior_mean | posterior_mode | posterior_mean | posterior_median`:
  default `calibration`.
- `filtered_vars`, `filter_step_ahead = [INTEGER1:INTEGER2]`: filtered
  variables and k-step ahead forecasts.
- `filter_covariance`: `Smoother.Variance` and the variances of the
  k-step ahead forecasts (`calib_smoother.variance`,
  `calib_smoother.k_step_ahead_variances`).
- `filter_decomposition`: the decomposition of the k-step ahead forecasts
  by shock (`calib_smoother.filter_decomposition`).
- `smoother_redux`: the smoother on the restricted state vector.
- `kalman_algo = INTEGER`: 0 to 4. As MATLAB Dynare with a stationary
  model, 0, 1, 3 and 4 are the multivariate Kalman smoother. 2 (MATLAB's
  univariate smoother) also runs the multivariate one: the results are
  the same unless the variance of the forecast errors is singular.
- `prefilter = 0`. `prefilter = 1` raises MATLAB's error when the observed
  variables have a non-zero steady state, and is not supported yet
  otherwise.

- `diffuse_filter`: the diffuse filter for models with unit roots or
  deterministic trends. Without OccBin constraints only `datafile`,
  `first_obs`, `nobs` and `kalman_algo = 3` can be given beside it. With OccBin constraints
  it works as in MATLAB Dynare (as do `kalman_algo` 3 and 4, which set
  it), for the piecewise smoother and for `smoother_inversion_filter`,
  and it stays in force for later smoother commands; a model with a unit
  root needs it there.

As in MATLAB Dynare, the initial variance of the state is the one that
the `lik_init` option of a previous `estimation` command left in force
(1, 2, 4 or 5; see `estimation`): with 4 the command stops with an error
where the Riccati equation has no solution. `diffuse_filter`, and
`kalman_algo` 3, replace 4 and 5 by the diffuse filter, also for the
smoother commands that follow; `kalman_algo = 4` does so only with
OccBin constraints, and is an error without them. The variances of
`smoothed_state_uncertainty` are computed if the previous `estimation`
command had that option.

`loglinear`, `diffuse_kalman_tol`,
`use_univariate_smoother_if_singularity_is_detected`,
`xls_sheet` and `xls_range` are not supported
yet (error). `heteroskedastic_filter` uses the `heteroskedastic_shocks`
block, also with OccBin's piecewise Kalman filter. With OccBin, `filter_covariance`, `filter_decomposition`
and `filter_initial_state` are not supported yet; with the inversion
filter, `filtered_vars` and `filter_step_ahead` are disabled, as in
MATLAB Dynare.

#### smoother2histval

*Command*: `smoother2histval (OPTIONS...);`

The smoothed values of the last smoother (of `estimation` or
`calib_smoother`; the posterior mean after an MCMC) in period `period`
(default: the last observation) as initial conditions, as MATLAB
Dynare's `smoother2histval.m`: `invars` (default: every smoothed
variable and shock) are copied to `outvars` (default: `invars`). After
a `loglinear` estimation the exponential of the smoothed variables is
taken. Without `outfile` the values become the `histval` of the
simulations that follow. With `outfile = FILENAME` nothing is set: the
values of the `orig_maximum_lag` periods up to `period` go to
`FILENAME.mat` (relative to the current folder), in the format of
MATLAB's `dseries.save` (`INIT__ = '1Y'`, `FREQ__`, `NAMES__`, `TEX__`,
`OPS__`, `TAGS__`, `DATA__`), which `histval_file` reads; as in MATLAB
the columns are named after `invars`, a directory in `FILENAME` is
joined to the file name without a separator, and an extension other
than `.mat` raises an error. The default columns are in declaration
order (MATLAB: decision-rule order). Parity test:
`test/parity/estimation_options3`.

#### filter\_initial\_state

*Block*: `filter_initial_state ;`

The values of the state variables in period 0 from which the Kalman
filter of `calib_smoother` and of the shock decompositions starts, e.g.
`k(0) = 7;` (only period 0, `VARIABLE_NAME(0)`). As in MATLAB Dynare,
only the values of state variables matter. Not supported yet with
OccBin and `smoother_redux`; the `estimation` command doesn't use it yet.

### Julia functions

```@docs
calibsmoother!
```


#### occbin\_write\_regimes

*Command*: `occbin_write_regimes (OPTIONS...);`

Writes the regime history of the last `occbin_solver` run or of the
last OccBin smoother to a **CSV** file (MATLAB Dynare writes an Excel
file): `<model folder>/output/<filename>.csv`, with columns `time`,
`regime_sequence` and `starting_period_of_regime`, the sequences written
as MATLAB's `int2str` does.

*Options*

- `simul` (the default) or `smoother`: which regime history.
- `filename = FILENAME`: default `<model name>_occbin_regimes`.
- `periods = [INTEGERS]`: the time labels of the rows, in order (as in
  MATLAB Dynare 7.2's code: row k holds the regime of period k of the
  history).

The options keep their values from one call to the next, as in MATLAB
Dynare.

### Shock decompositions

The commands of MATLAB Dynare 7.2's shock decompositions. They run the
smoother of `calib_smoother` (at `parameter_set`; by default the
posterior mean after an MCMC, else the posterior mode) on the data of
the command (`datafile`, `first_obs`, `nobs`; by default those of the
estimation) and decompose the smoothed variables, in deviation from the
steady state, with the first-order decision rule. The smoother's results
are not stored. The decompositions are stored in
`context.results.model_results[1].estimation.shock_decomposition`, with
MATLAB's names: arrays variable × component × period, variables in
declaration order (auxiliary variables included), components the shocks
in declaration order, the initial values and the smoothed value.

#### shock\_decomposition

*Command*: `shock_decomposition (OPTIONS...) [VARIABLE_NAME]...;`

`shock_decomposition` (MATLAB's `oo_.shock_decomposition`). Options:
`parameter_set`, `datafile`, `first_obs`, `nobs`, `init_state` (0: the
shocks from period 1; 1: from period 2), `use_shock_groups [= NAME]`,
`nograph`, `prefilter = 0`. Not supported yet (error): `with_epilogue`
(the preprocessor's JSON output has no epilogue block), `loglinear`,
`diffuse_filter`, `diffuse_kalman_tol`, `xls_sheet`, `xls_range`. The
pinned preprocessor (`DynarePreprocessor_jll` 7.0) rejects `kalman_algo`,
`kalman_tol`, `use_univariate_filters_if_singularity_is_detected` and
`forecast_type` in this command, and writes invalid JSON for
`colormap`. The variable list and `use_shock_groups` only select what is
plotted.

#### shock\_groups

*Block*: `shock_groups ;` or `shock_groups (name = NAME);`

Groups of shocks, `'LABEL' = SHOCK_NAME, ...;`, used by
`use_shock_groups` (without a name: `default`). The decompositions are
not changed: the graphs (and [`Dynare.shock_decomposition`](@ref)) sum
the contributions of each group, and put the shocks of no group with the
initial values (`Others + Initial Values`).

#### realtime\_shock\_decomposition

*Command*: `realtime_shock_decomposition (OPTIONS...) [VARIABLE_NAME]...;`

For each sample end `j` from `presample + 1` to `nobs`, the smoother on
the first `j` observations and the decomposition of its smoothed
variables, extended by `forecast` periods; stored as MATLAB does in
`realtime_shock_decomposition`, `conditional_shock_decomposition`,
`realtime_forecast_shock_decomposition` and
`realtime_conditional_shock_decomposition` (dictionaries keyed by
`"pool"` and `"time_<j>"`). Options: `nobs` (needed without an
estimation before), `first_obs`, `datafile`, `parameter_set`,
`presample` (as MATLAB's code: 1 by default, and at most the presample of
the estimation minus 1), `forecast`, `save_realtime = [INTEGERS]`,
`fast_realtime = [INTEGERS]` (MATLAB's approximation: the smoother only
for the samples ending there), `use_shock_groups`, `nograph`.

#### initial\_condition\_decomposition

*Command*: `initial_condition_decomposition (OPTIONS...) [VARIABLE_NAME]...;`

The decomposition of the smoothed variables into the contributions of
the smoothed values of each endogenous variable in period 1 and of the
shocks (`initval_decomposition`), on the sample of the estimation. The
graphs are always made (`nodisplay`: not shown). Options: `nodisplay`,
`graph_format`, `fig_name`, `type`, `diff`, `flip`; the other plotting
options of the manual raise an error.

#### squeeze\_shock\_decomposition

*Command*: `squeeze_shock_decomposition [VARIABLE_NAME]...;`

Keeps only the variables of the list and those plotted by
`plot_shock_decomposition` in every stored decomposition (`i_var`).

#### plot\_shock\_decomposition

*Command*: `plot_shock_decomposition (OPTIONS...) [VARIABLE_NAME]...;`

Graphs of a stored decomposition, saved in the model's `graphs` folder.
Options: `realtime = 0 | 1 | 2 | 3` (historical; realtime; one-step
conditional; forecast), `vintage = INTEGER`, `use_shock_groups [= NAME]`,
`type = qoq | yoy` (`aoa` is not supported yet), `diff`, `flip`,
`fig_name`, `graph_format` (`eps` and `fig` are saved as `png`; `none`),
`nodisplay`, `nograph` (the variables are still recorded for
`squeeze_shock_decomposition`, as in MATLAB Dynare). The other options
raise an error. (`use_shock_groups = default` is a syntax error for the
preprocessor: write `use_shock_groups` alone.)

```@docs
Dynare.shock_decomposition
```
