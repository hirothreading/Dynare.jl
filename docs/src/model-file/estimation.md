
Provided that you have observations on some endogenous variables, it is
possible to use Dynare to estimate some or all parameters. Bayesian techniques (as in
*Fernández-Villaverde and Rubio-Ramírez (2004)*, *Rabanal and
Rubio-Ramirez (2003)*, *Schorfheide (2000)* or *Smets and Wouters
(2003)*) are available. Using Bayesian methods, it is possible to
estimate DSGE models.

Note that in order to avoid stochastic singularity, you must have at
least as many shocks or measurement errors in your model as you have
observed variables.

Before using the estimation commands described below, you need to define some elements
of the state space representation of the model. At the minimum,
you need to declare the observed variables with `var_obs` and, possibly, deterministic trends
with `observation_trends` (see the previous section: `State space, filtering and smoothing`)

### Dynare commands

#### estimated_params

*Block*: `estimated_params ;`

*Block*: `estimated_params (overwrite) ;`

This block lists all parameters to be estimated and specifies bounds and
priors as necessary.

Each line corresponds to an estimated parameter.

In a maximum likelihood or a method of moments estimation, each line
follows this syntax:

```
    stderr VARIABLE_NAME | corr VARIABLE_NAME_1, VARIABLE_NAME_2 | PARAMETER_NAME
    , INITIAL_VALUE [, LOWER_BOUND, UPPER_BOUND ];
```

In a Bayesian MCMC or a penalized method of moments estimation, each
line follows this syntax:

```
    stderr VARIABLE_NAME | corr VARIABLE_NAME_1, VARIABLE_NAME_2 | PARAMETER_NAME | DSGE_PRIOR_WEIGHT
    [, INITIAL_VALUE [, LOWER_BOUND, UPPER_BOUND]], PRIOR_SHAPE,
    PRIOR_MEAN, PRIOR_STANDARD_ERROR [, PRIOR_3RD_PARAMETER [,
    PRIOR_4TH_PARAMETER [, SCALE_PARAMETER ] ] ];
```

The first part of the line consists of one of the four following
alternatives:

-   `stderr VARIABLE_NAME`

    Indicates that the standard error of the exogenous variable
    VARIABLE_NAME, or of the observation error/measurement errors
    associated with endogenous observed variable VARIABLE_NAME, is to
    be estimated.

-   `corr VARIABLE_NAME1, VARIABLE_NAME2`

    Indicates that the correlation between the exogenous variables
    VARIABLE_NAME1 and VARIABLE_NAME2, or the correlation of the
    observation errors/measurement errors associated with endogenous
    observed variables VARIABLE_NAME1 and VARIABLE_NAME2, is to be
    estimated. Note that correlations set by previous shocks-blocks or
    estimation-commands are kept at their value set prior to estimation
    if they are not estimated again subsequently. Thus, the treatment is
    the same as in the case of deep parameters set during model
    calibration and not estimated.

-   `PARAMETER_NAME`

    The name of a model parameter to be estimated

-   `DSGE_PRIOR_WEIGHT`

    Special name for the weigh of the DSGE model in DSGE-VAR model.

The rest of the line consists of the following fields, some of them
being optional:

- `INITIAL_VALUE`

Specifies a starting value for the posterior mode optimizer or the
maximum likelihood estimation. If unset, defaults to the prior mean.

- `LOWER_BOUND`

Currently not supported

- `UPPER_BOUND`

Currently not supported

- `PRIOR_SHAPE`

A keyword specifying the shape of the prior density. The possible values
are: `beta_pdf`, `gamma_pdf`, `normal_pdf`, `uniform_pdf`,
`inv_gamma_pdf`, `inv_gamma1_pdf`, `inv_gamma2_pdf` and `weibull_pdf`.
Note that `inv_gamma_pdf` is equivalent to `inv_gamma1_pdf`.

- `PRIOR_MEAN`

The mean of the prior distribution.

- `PRIOR_STANDARD_ERROR`

The standard error of the prior distribution.

- `PRIOR_3RD_PARAMETER`

Currently not supported except for the Uniform

- `PRIOR_4TH_PARAMETER`

Currently not supported

- `SCALE_PARAMETER`

A parameter specific scale parameter for the jumping distribution's
covariance matrix of the Metropolis-Hasting algorithm.

Note that INITIAL_VALUE, LOWER_BOUND, UPPER_BOUND, PRIOR_MEAN,
PRIOR_STANDARD_ERROR, PRIOR_3RD_PARAMETER, PRIOR_4TH_PARAMETER and
SCALE_PARAMETER can be any valid EXPRESSION. Some of them can be empty,
in which Dynare will select a default value depending on the context and
the prior shape.

In case of the uniform distribution, it can be specified either by
providing an upper and a lower bound using
`PRIOR_3RD_PARAMETER` and
`PRIOR_4TH_PARAMETER` or via mean and
standard deviation using `PRIOR_MEAN`,
`PRIOR_STANDARD_ERROR`. The other two will
automatically be filled out. Note that providing both sets of
hyperparameters will yield an error message.

As one uses options more towards the end of the list, all previous
options must be filled: for example, if you want to specify
SCALE_PARAMETER, you must specify `PRIOR_3RD_PARAMETER` and
`PRIOR_4TH_PARAMETER`. Use empty values, if these parameters don't
apply.

#### Parameter transformation

Sometimes, it is desirable to estimate a transformation of a parameter
appearing in the model, rather than the parameter itself. It is of
course possible to replace the original parameter by a function of the
estimated parameter everywhere is the model, but it is often
unpractical.

In such a case, it is possible to declare the parameter to be estimated
in the parameters statement and to define the transformation, using a
pound sign (\#) expression.

##### Example

```
     parameters bet;

     model;
     # sig = 1/bet;
     c = sig*c(+1)*mpk;
     end;

     estimated_params;
     bet, normal_pdf, 1, 0.05;
     end;
```

It is possible to have several `estimated_params` blocks. By default,
subsequent blocks are concatenated with the previous ones; this can be
useful when building models in a modular fashion (see also
`estimated_params_remove` for that use
case). However, if an `estimated_params` block has the `overwrite`
option, its contents becomes the new list of estimated parameters,
cancelling previous blocks; this can be useful when doing several
estimations in a single `.mod` file.

#### estimated\_params\_init

*Block*: `estimated_params_init ;`

*Block*: `estimated_params_init (OPTIONS...);`

This block declares numerical initial values for the optimizer when
these ones are different from the prior mean. It should be specified
after the `estimated_params` block as otherwise the specified starting
values are overwritten by the latter.

Each line has the following syntax:

```
    stderr VARIABLE_NAME | corr VARIABLE_NAME_1, VARIABLE_NAME_2 | PARAMETER_NAME, INITIAL_VALUE;
```

#### estimation

*Command*: `estimation [VARIABLE_NAME...];`

*Command*: `estimation (OPTIONS...)[VARIABLE_NAME...];`

This command runs Bayesian  estimation.

The options below are supported; `nograph` (no graphs), `nodiagnostic`
(Dynare.jl computes no MCMC convergence diagnostics) and `order = 1` are
also accepted. Any other option of the MATLAB Dynare manual raises an
error.


##### Options

- `datafile = FILENAME`

The datafile must be in CSV format

```
    estimation(datafile='../fsdat_simul.csv',...);
```

- `nobs = INTEGER`

The number of observations following `first_obs` to be used.
Default: all observations in the file after `first_obs`.

- `first_obs = INTEGER`

The number of the first observation to be used. In case of estimating a
DSGE-VAR, `first_obs` needs to be larger than the number of lags.
Default: `1`.

- `plot_priors = INTEGER`: Control the plotting of priors, `0`, no prior plot, `1`, pPrior density for each estimated parameter is plotted. It is
    important to check that the actual shape of prior densities matches
    what you have in mind. Ill-chosen values for the prior standard
    density can result in absurd prior densities (default valueL `1`).

- `mh_replic = INTEGER`

Number of replications for each chain of the Metropolis-Hastings
algorithm. The number of draws should be sufficient to achieve
convergence of the MCMC and to meaningfully compute posterior objects.
Default: `20000`.

- `mh_nblocks = INTEGER`

Number of parallel chains for Metropolis-Hastings algorithm. Default:
`2`. When Julia runs with several threads (`julia --threads=auto`, or
the `JULIA_NUM_THREADS` environment variable), the chains run in
parallel; the draws are the same as with a single thread.

- `mh_jscale = DOUBLE`

The scale parameter of the jumping distribution's covariance matrix. The default value is rarely
satisfactory. This option must be tuned to obtain, ideally, an
acceptance ratio of 25%-33%. Basically, the idea is to increase the
variance of the jumping distribution if the acceptance ratio is too
high, and decrease the same variance if the acceptance ratio is too low.
In some situations it may help to consider parameter-specific values for
this scale parameter. This can be done in the
`estimated_params` block. The proposal covariance is `mh_jscale^2`
times the inverse Hessian at the mode, as in MATLAB Dynare.
Default: `2.38/sqrt(n)`, where `n` is the number of estimated
parameters.

- `smoother`

The estimation command always runs the Kalman smoother at the end (at
the posterior mode, or at the posterior mean after an MCMC), as MATLAB
Dynare does; `smoother` also makes it run with `mode_compute = 0`
without a mode file (at the initial values). Results (smoothed,
updated, filtered and k-step ahead variables, smoothed shocks) are in
`context.results.model_results[1].estimation.smoother`.

With `mh_replic > 0`, `smoother` (or `filter_step_ahead`) runs the
posterior smoother instead, as MATLAB Dynare: the smoother at
`sub_draws` parameter draws (below), then the posterior mean, median, variance, HPD interval and deciles of
the smoothed, updated and filtered variables, the smoothed shocks and
the initial state (and with OccBin, of the regime duration and start in
each period), in
`context.results.model_results[1].estimation.posterior_smoother` (a
`PosteriorSmootherResults`). The classical smoother then does not run.
Draws where the smoother fails are dropped, as in MATLAB. With OccBin
and `smoothed_state_uncertainty`, the smoother of each draw restarts
from a random initial state, as MATLAB Dynare 7.2 does. With unit roots
(`diffuse_filter`) that state is drawn from its correct variance, where
Dynare 7.2's is wrong (see `lik_init`), so the draws' smoothed variables
differ from Dynare 7.2's. The kernel density estimates are not computed.

- `mh_tune_jscale [= DOUBLE]`

Before the MCMC, tune `mh_jscale` so that the acceptance rate is close
to the given target (default `0.33`), as MATLAB Dynare's
`calibrate_mh_scale_parameter.m`: a random-walk chain from the mode,
whose scale is corrected every 1000 draws from the acceptance rate of
the last 1000, until for more than 4 corrections in a row the overall
rate is within 0.05 of the target and the last one within 0.02, or
200000 draws (MATLAB's defaults, which the `.mod` file can't change;
the Julia function `tune_mh_jscale` takes them as `MHTuneOptions`). As
in MATLAB, a step without any accepted draw divides the scale by 10 and
leaves a correction of 0 that later steps can carry, which can end the
tuning at a scale of 0. Not with `mh_jscale` (the preprocessor's error).
With `load_mh_file` or `mh_recover` the previous run's proposal is used.

- `mh_tune_guess = DOUBLE`

The starting value of the tuning. Default: `2.38/sqrt(n)`.

- `load_mh_file`

Continue the MCMC of the previous run of the model: each chain goes on
from its last draw, with that run's proposal (Cholesky factor and
scale) and number of chains, for `mh_replic` more draws (`mh_replic =
0`: no new draws, the posterior statistics and analyses of the previous
draws). `mh_drop` applies to all the draws. The draws are read from
`<model>/metropolis`, where every MCMC run of Dynare.jl saves its chains
(`<model>_mh_history.jls`, `<model>_mh_blck<b>.jls`, with each chain's
random stream, so that a run of `n` draws continued by `m` gives the
draws of a run of `n + m`), or, if Dynare.jl has no files there, MATLAB
Dynare's files (`<model>_mh_history_<k>.mat`, `<model>_mh<f>_blck<b>.mat`;
the chains then continue with new random streams, those of the slice
sampler with MATLAB's). As in MATLAB, the
previous run must have ended, and `load_mh_file` is ignored with
`mode_compute = 0` and no `mode_file` (no MCMC), except with the slice
sampler. `load_results_after_load_mh`
raises an error.

- `mh_recover`

Complete an MCMC that was interrupted (Dynare.jl's files only): the
chains that ended are kept, the others continue from their last saved
draw (each chain's file is saved every 1000 draws, or as they are drawn
with the slice sampler, and at its end) with
their saved random stream, so that the result is the uninterrupted
run's. `mh_replic` is the interrupted run's. MATLAB's error if the run
ended ("mh_recover option not required!").

- `posterior_sampling_method = NAME`

The sampler of the posterior distribution:
`'random_walk_metropolis_hastings'` (the default), `'slice'`, the
slice sampler (Neal, 2003; Planas and Rossi, 2014), or one of three
samplers that start from draws of the prior: `'hssmc'` (the sequential
Monte Carlo of Herbst and Schorfheide, 2014), `'dsmh'` (the dynamic
striated Metropolis-Hastings of Waggoner, Wu and Zha, 2016) and
`'dime_mcmc'` (the ensemble sampler of Boehl, 2022). Dynare's other
samplers (`'tailored_random_block_metropolis_hastings'`,
`'independent_metropolis_hastings'`, `'online'`) raise an error.

The samplers that start from the prior need no posterior mode:
`mode_compute`, `mh_replic`, `mh_nblocks`, `mh_drop` and `load_mh_file`
have no effect, and there are no convergence diagnostics. They evaluate
the posterior of their particles in parallel when Julia runs with
several threads (`julia --threads=auto`); the draws don't depend on the
number of threads. `'hssmc'` and `'dsmh'` estimate the log marginal
data density. The posterior statistics, `bayesian_irf`,
`moments_varendo`, `smoother` and `forecast` use their draws as those
of an MCMC. Details are in `Dynare.smc_sampler_results()`. Their options
in `posterior_sampler_options`, with the default values:

    - `'hssmc'`: `'particles'` (20000), `'steps'` (25), the number of
      tempering stages, `'lambda'` (2), the curvature of their schedule,
      `'scale'` (0.5) and `'target'` (0.25), the first scale of the
      proposal and the acceptance rate it is tuned to;
    - `'dsmh'`: `'H'` (25), the number of stages, `'N'` (200) draws kept
      in each of `'G'` (10) groups, one out of `'tau'` (10), `'M'` (20)
      striations, `'K'` (10) iterations of each group to tune the scale to
      an acceptance rate between `'alpha0'` (0.2) and `'alpha1'` (0.3);
    - `'dime_mcmc'`: `'niter'` (1500) iterations of `'nchain'` (five times
      the number of parameters) chains, of which the last `'tune'`
      (`50000/nchain`) and one more are kept, `'aimh_prob'` (0.1),
      `'df_proposal_dist'` (10) and `'rho'` (0.999) for the global
      proposal, `'gamma'` (`2.38/sqrt(2n)`) and `'sigma'` (1e-5) for the
      local one. It sets `prior_trunc` to 0. As in MATLAB Dynare 7.2 its
      acceptance ratio leaves out the Jacobian of the transformation of
      the bounded parameters, so that its draws are not exactly from the
      posterior: prefer another sampler until this is settled.

The slice sampler draws the parameters one after the other, each from
its conditional distribution, and has no scale to tune: every draw is
accepted. One draw takes several evaluations of the posterior for each
parameter (their number is displayed), so `mh_replic` should be much
smaller than with the Metropolis-Hastings; its default is the same,
`20000`. It works with OccBin's likelihoods. As in MATLAB:
no mode search runs, whatever `mode_compute` is, unless
`slice_initialize_with_mode` is given; one chain starts from the prior
mode, several start from draws of the prior; `prior_trunc` becomes
`1e-10` if it is 0, for this and the following commands; and
`oo_.posterior_mode` is the draw with the largest posterior. The bounds of
`estimated_params` bound the draws. The uniform random numbers of each
chain are those of MATLAB Dynare for the same seed (`set_dynare_seed`), so
that one chain, or several with uniform priors, give MATLAB's draws, except
with OccBin's inversion filter and with `'rotated'`; the starting points of
several chains with other priors differ.

- `posterior_sampler_options = (NAME, VALUE, ...)`

The options of the sampler. An option that Dynare.jl doesn't support raises
an error, one that Dynare doesn't know a warning. With `'slice'`:

  - `'initial_step_size'`: the initial size of the interval around the last
    draw, as a share of the distance between the bounds, strictly between
    0 and 1. Default: `0.8`.
  - `'rotated'`: `1` to draw along the eigenvectors of a covariance matrix
    in the place of the parameters. It needs `'use_mh_covariance_matrix'` with
    `load_mh_file`, or `'slice_initialize_with_mode'`. Default: `0`.
  - `'use_mh_covariance_matrix'`: `1` to use, with `load_mh_file` and
    `'rotated'`, the covariance matrix of the draws of the previous run
    (of either sampler) that its `mh_drop` kept. Default: `0`.
  - `'slice_initialize_with_mode'`: `1` to run the mode search
    (`mode_compute`, or `mode_file`) first and start the chains from the mode;
    with `'rotated'`, the inverse Hessian there gives the directions.
    Default: `0`.
  - `'mode_files'`: for a posterior with several modes, a `.mat` file
    with a matrix `xparams`, one mode in each column (at least two), the parameters
    in MATLAB's order. Each iteration then also draws along the
    lines between the nearest mode and the others.
  - `'use_prior_draws'`: `1` to try up to 10 draws from the prior
    before each iteration, until an iteration accepts none. Default: `0`.
  - `'fast_likelihood_evaluation_for_rejection'`,
    `'fast_likelihood_evaluation_for_rejection_penalty'`: accepted; Dynare.jl
    evaluates the likelihood completely, which gives the same draws.
  - `'save_tmp_file'`: `1` (the default) to save the chains as they are
    drawn, for `mh_recover`; with `0`, every 1000 draws and at the end.
  - `'save_iter_info_file'`: `1` (the default) to save information on the last
    iteration in `<model>/metropolis/slice_iter_info_<chain>.jls`.

With `'random_walk_metropolis_hastings'`:

  - `'proposal_distribution'`: `'rand_multivariate_normal'` (the default) or
    `'rand_multivariate_student'`, with `'student_degrees_of_freedom'`
    (default: `3`).
  - `'use_mh_covariance_matrix'`: `1` to use, with `load_mh_file`, the
    covariance matrix of the previous draws for the proposal, with the scale
    `mh_jscale` of this command. Default: `0`.
  - `'scale_file'`: a `.mat` file with the scale (`Scale`) of the proposal, which
    replaces `mh_jscale`.
  - `'save_tmp_file'`: `1` to save the chains every 20 draws (less often in long
    chains) in the place of every 1000. Default: `0`.

- `sub_draws = INTEGER`, `posterior_max_subsample_draws = INTEGER`

The number of parameter draws of the posterior analyses below and of
the smoother and forecasts after an MCMC. Default: `min(1200, kept
draws)` (`posterior_max_subsample_draws`, default 1200). As MATLAB's
code: for the smoother and forecasts, when it equals the kept draws of
one chain, the first `sub_draws` kept draws (chain 1, then chain 2...),
otherwise draws taken at random with replacement; for `bayesian_irf` and
`moments_varendo` always at random. `sub_draws = 0` skips the analyses.
The random draws use Julia's global random number generator, which each
run starts from seed 0 as MATLAB Dynare does (see `set_dynare_seed`): two
runs of the same `.mod` file give the same draws; `set_dynare_seed('clock')`
in the file gives other draws at each run.

- `bayesian_irf`, `irf = INTEGER`, `relative_irf`, `irf_shocks = (VARIABLE_NAME...)`, `irf_plot_threshold = DOUBLE`

Posterior IRFs (MATLAB's `oo_.PosteriorIRF.dsge`): the first-order IRFs
of `stoch_simul` at each parameter draw (`irf` periods, default 40; to
the shocks of `irf_shocks`, default all; with `relative_irf` 100 times
the response to a unit shock), then their posterior mean, median,
variance, HPD interval (`mh_conf_sig`) and deciles, for the variables
listed after the command (all endogenous variables by default). A
response whose range is at most 1e-12 is stored as 0, as MATLAB. Results:
`Dynare.posterior_irf_results(context)`. No graphs
(`irf_plot_threshold` is accepted for them). With OccBin constraints,
MATLAB's message and nothing computed.

- `moments_varendo`, `ar = INTEGER`, `conditional_variance_decomposition = [INTEGER...]`, `contemporaneous_correlation`, `nodecomposition`

Posterior theoretical moments (MATLAB's
`oo_.PosteriorTheoreticalMoments.dsge`) of the listed variables at
each parameter draw: covariance, autocorrelations up to `ar` lags
(default 5), contemporaneous correlation (with
`contemporaneous_correlation`), variance decomposition (unless
`nodecomposition` or a single shock; as a share, MATLAB displays it in
percent) and conditional variance decomposition at the given horizons,
with their posterior statistics. Results:
`Dynare.posterior_moments_results(context)`. Not with measurement errors
yet; with OccBin constraints, MATLAB's message and nothing computed.

- `smoother_redux`

Run the smoother on the restricted state vector (observed and lagged
variables) and reconstruct the other variables, as MATLAB Dynare. With
OccBin, the smoothed state uncertainty is only filled for the restricted
variables (zero elsewhere), as in MATLAB Dynare 7.2.

- `forecast = INTEGER`, `conf_sig = DOUBLE`

Without an MCMC, the forecast from the last smoothed values (analytic
bands, `conf_sig`). After an MCMC, as MATLAB Dynare, the forecasts at
each of the `sub_draws` parameter draws from that draw's last smoothed
values, without shocks (`MeanForecast`) and with shocks drawn for each
draw (`PointForecast`; with measurement errors also `PointForecastME`),
and their posterior statistics (`mh_conf_sig`), in the
`mean_forecast`, `point_forecast` and `point_forecast_me` fields of
`context.results.model_results[1].estimation.posterior_smoother` (all
endogenous variables); the smoother runs at those draws even without
the `smoother` option. Not yet with `loglinear`, `prefilter`, trends or
`maximum_lag > 1`.

With OccBin constraints, the forecasts after an MCMC are piecewise-linear
simulations from the last smoothed state of each draw (piecewise Kalman
smoother or inversion filter), so that a constraint that binds at the end
of the sample goes on binding as long as the solution implies; the shocks
of the point forecast are unexpected in each period. They differ on
purpose from MATLAB Dynare 7.2, whose results are wrong: it starts from
the smoothed state less the steady state, adds the steady state twice to
the forecast, and stops with an error unless `forecast = 8`. A draw whose
simulation fails is left out of the statistics of the forecasts, with a
message (MATLAB stops). Without an MCMC, the forecast is the linear one,
also with OccBin constraints, as in MATLAB Dynare.

- `consider_all_endogenous`

Smooth all endogenous variables (Dynare.jl always does).

- `filter_step_ahead = [INTEGER1:INTEGER2]`

The k-step ahead filtered variables to compute.

- `filtered_vars`

The filtered variables, E(y_{t+1} | data up to t): implies
`filter_step_ahead = [1]` when `filter_step_ahead` is not given, as in
MATLAB Dynare (`filter_step_ahead` implies `filtered_vars`). Dynare.jl
always stores the one-step ahead filtered variables.

- `filter_covariance`

The variances of the filter: Var(y_t | data up to t - 1), all
endogenous variables, periods 1 to nobs + 1 (MATLAB's
`oo_.Smoother.Variance`), and with `filter_step_ahead` the variances of
the k-step ahead forecasts (`oo_.FilteredVariablesKStepAheadVariances`),
in `context.results.model_results[1].estimation.smoother_info`
(`variance`, `k_step_ahead_variances`). Not yet with OccBin constraints,
`smoother_redux` or after an MCMC.

- `filter_decomposition`

With `filter_step_ahead` (or `filtered_vars`), the decomposition of the
k-step ahead filtered variables by shock
(`oo_.FilteredVariablesShockDecomposition`: step × variable × shock ×
period), in `...estimation.smoother_info.filter_decomposition`. Same
restrictions as `filter_covariance`.

- `mode_check`

After the mode search (or at the mode of `mode_file` with
`mode_compute = 0`), the log posterior kernel and the log likelihood
kernel (log likelihood plus the log prior at the mode) on a grid of each
estimated parameter around the mode, the other parameters at the mode,
as MATLAB Dynare's `mode_check.m` (also its grid where a bound is
infinite). Values in
`context.results.model_results[1].estimation.mode_check` (a
`ModeCheckResults`; `NaN` where the model can't be evaluated), plots in
`<model>/graphs/CheckPlots_<k>.png` (unless `nograph`).

- `mode_check_neighbourhood_size = DOUBLE`

The width of the grid, as a share of the mode's value. Default: `0.5`.
`Inf` (the whole domain) works in MATLAB Dynare but the preprocessor
writes it into its JSON output as `Inf`, which is not JSON: in
Dynare.jl only through the function `mode_check` for now.

- `mode_check_symmetric_plots = INTEGER`

`1` (default): grids symmetric around the mode when the bounds allow;
`0`: not.

- `mode_check_number_of_points = INTEGER`

The number of points of each grid (plus the mode). Default: `20`.

- `mode_compute = INTEGER`

`5` (newrat, the default), `4` (csminwel, Christopher Sims' optimizer as
MATLAB Dynare ships it, with MATLAB's random perturbation of its "cliff"
step), `8` (Dynare's own Nelder-Mead simplex), `9` (CMA-ES, an evolution
strategy that searches at random within the bounds of the parameters; its
draws are not MATLAB's, so it ends at the same mode only up to its
tolerances), `2` (simulated annealing, a random search within the bounds of
the parameters, with MATLAB's draws; it needs many evaluations), `101`
(SolvOpt, for two parameters or more; it stops with an error message in
its result when a point next to its last one has no likelihood) or `0` (no mode search: the
mode comes from `mode_file`; without `mode_file`, no MCMC is run). After a
search, the posterior covariance is the inverse of MATLAB Dynare's
numerical Hessian.

- `optim = (NAME, VALUE, ...)`

Options of the optimizer, as in MATLAB Dynare. With `mode_compute = 5`
(newrat): `'MaxIter'`, `'TolFun'`, `'TolGstep'`, `'verbosity'`, and
`'Hessian'` (1 only), `'robust'` (false only), `'SaveFiles'` (0 only);
`'TolGstepRel'` raises an error. With `mode_compute = 4` (csminwel):
`'MaxIter'`, `'TolFun'`, `'NumgradEpsilon'`, `'verbosity'`,
`'InitialInverseHessian'` (`'eye(n)*c'` or `'c*eye(n)'`),
`'NumgradAlgorithm'` (2 only), `'SaveFiles'` (0 only). With
`mode_compute = 8` (simplex): `'MaxIter'` (default 10000) and
`'MaxFunEvals'` (default: `'MaxFunEvalFactor'`, 500, times the number of
parameters), which hold for each of the at most three rounds of the search,
`'TolFun'` and `'TolX'` (1e-4), `'InitialSimplexSize'` (0.05) and
`'verbosity'`. With `mode_compute = 9` (CMA-ES): `'MaxIter'` (generations),
`'MaxFunEvals'` (tested at the end of a generation), `'TolFun'` and `'TolX'`
(1e-7), `'verbosity'`, `'SaveFiles'` (no effect: no file is written) and
`'CMAESResume'` (0 only). The generations are printed only with
`'verbosity'`. With `mode_compute = 2` (simulated annealing): `'MaxIter'`
(evaluations, 100000), `'initial_temperature'` (15), `'rt'` (0.1, the
factor of the temperature), `'ns'` (10 cycles over the parameters between
two adjustments of the steps), `'nt'` (10 adjustments for each
temperature), `'neps'` (10) and `'TolFun'` (1e-8; the search ends when the
values at the end of the last `neps` temperatures are within `TolFun`),
`'initial_step_length'` (1), `'step_length_c'` (0.1) and `'verbosity'`.
With `mode_compute = 101` (SolvOpt): `'MaxIter'` (15000), `'TolFun'` and
`'TolX'` (1e-6), `'SpaceDilation'` (2.5), `'LBGradientStep'` (1e-11) and
`'verbosity'`. An unknown name
gives a warning, as in MATLAB Dynare; `optim` is ignored with
`mode_compute = 0`.

- `presample = INTEGER`

The number of observations after `first_obs` that go through the Kalman
filter but are left out of the likelihood. Default: `0`. Also with
OccBin constraints (both filters).

- `lik_init = INTEGER`

The initial variance of the state in the Kalman filter and smoother: `1`
the unconditional variance (default; the model must be stationary), `2`
ten times the identity matrix (MATLAB's `Harvey_scale_factor`), with a
zero initial state, `3` the diffuse filter (also set by `diffuse_filter`
and by `kalman_algo` 3 or 4), `4` the solution of the Riccati equation of
the Kalman filter (where it has none, the likelihood says so and uses `1`,
and the smoother stops with an error), `5` ten on the unit roots and the
unconditional variance for the stationary variables. The value stays in
force for the `calib_smoother` commands that follow. As in MATLAB Dynare
7.2, the likelihood with `5` gives most nonstationary variables a zero
variance, or stops, depending on the order of the variables: prefer
`diffuse_filter`. With
OccBin constraints `2` and `3` work as in MATLAB Dynare; after diffuse
periods the constraint is ignored for one more period, as there. One
difference: with `smoothed_state_uncertainty`, the variances of the
diffuse periods (and of period 0) are the correct ones, while Dynare 7.2
leaves a term of its recursion unchanged at an observation whose diffuse
forecast error variance is zero (the smoothed series are the same). The
`forecast` option without an MCMC then gives MATLAB Dynare's forecast,
which is linear: it starts from the last smoothed values and ignores
the constraint.

With the diffuse filter the classical smoother at the end of the
estimation is MATLAB Dynare's diffuse smoother (initial variances of
`compute_Pinf_Pstar.m`; univariate steps where needed, as MATLAB
switches to its univariate smoother). It stores the smoothed, updated
and filtered variables, the k-step ahead forecasts of
`filter_step_ahead`, the smoothed shocks and measurement errors, and
in `...estimation.smoother_info` the steady state, the constant and the
trend coefficients; models with observation trends (or Dynare.jl's
`deterministic_trends`) and unit roots are estimated only with the
diffuse filter. Not available on this path: the smoothed initial state
(`initial_state` is NaN), `filter_covariance`, `filter_decomposition`,
`smoothed_state_uncertainty`, `smoother_redux`, `loglinear`,
`prefilter = 1`, the `forecast` and `moments_varendo` options and the
smoother after an MCMC (all raise an error). Parity test:
`test/parity/estimation_options3`.

As in MATLAB Dynare, the Kalman filters of the likelihood switch to the
steady-state Kalman filter once the Kalman gain has converged: from the
first period in which no element of the gain moves by more than
MATLAB's `options_.riccati_tol` (default `1e-6`), the last gain and
forecast error variance are kept (after the last missing observation
only). The diffuse filter during the diffuse periods, the smoothers and
the OccBin filters never switch (with `lik_init = 3` the filter that
follows the diffuse periods does). `riccati_tol` is not an option of `estimation` (in MATLAB
either): a `.mod` file sets it before the command with MATLAB's line
`options_.riccati_tol = -1;` (a negative value runs the full filter in
every period), Julia code with `Dynare.set_riccati_tol!(context, -1)`.
Parity test: `test/parity/likelihood_filters`.

With OccBin constraints and the piecewise Kalman filter, a log
likelihood above `1e7` in absolute value is rejected (MATLAB's error
code 50 with penalty `0.1`: the optimizers' penalty, `NaN` in
`mode_check`, a rejected draw in the MCMC), as the local patch of
`dsge_likelihood.m` in the Dynare 7.2 installs of this project does;
stock Dynare 7.2 returns such values as valid likelihoods. A `.mod` file
restores stock 7.2's behaviour with the line
`options_.occbin.likelihood.trap = false;` (a Dynare.jl setting, not a
MATLAB option), Julia code with
`Dynare.set_occbin_likelihood_trap!(context, false)`. The inversion
filter is not concerned. Parity test: `test/parity/local_fixes`.

- `prefilter = INTEGER`

`1`: each observed variable is demeaned before the estimation (its
mean over the sample, after the logarithm with `loglinear`), as in
MATLAB Dynare; the steady state of the observed variables must then be
zero (its logarithm with `loglinear`), otherwise MATLAB's error "The
option "prefilter" is inconsistent with the non-zero mean measurement
equations in the model." is raised. The smoothed, updated, filtered and
k-step ahead values of the observed variables get the mean of the data
as constant. Default: `0`. Not with OccBin constraints (MATLAB's error),
nor yet with trends, the `forecast` option, or the smoother after an
MCMC; the commands that come after such an estimation (`forecast`,
`conditional_forecast`, `calib_smoother`, the shock decompositions)
raise an error.

- `loglinear`

Log-linear approximation: the first-order solution of the logarithms of
the variables (MATLAB Dynare's rescaling of the decision rules), and the
logarithm of the data (unless `logdata`). The smoothed, updated and
filtered variables are logarithms (constant `log(ys)`); as in MATLAB,
the initial state `initial_state` adds the steady state in levels. Every
variable must have a positive steady state. Not yet with OccBin
constraints, trends, the `forecast` option or the smoother after an
MCMC; the commands after such an estimation raise an error, except
`smoother2histval`, which takes the exponential of the smoothed
variables as MATLAB does.

- `logdata`

With `loglinear`: the data are already in logarithms.

- `nodisplay`

Graphs are saved as files but not displayed (Dynare.jl displays graphs
only in VS Code's plot pane). As in MATLAB Dynare, this holds for the
rest of the run.

- `mode_file = FILENAME`

A posterior mode saved by an earlier run: MATLAB Dynare's
`<model>/Output/<model>_mode.mat`, or the context Dynare.jl saves in
`<model>/output/<model>.jls` (give the file, or the `<model>` folder).
A relative name is looked for in the folder of the `.mod` file, then in
the current folder. With `mode_compute = 0`, the mode and the Hessian
at the mode are taken from the file; otherwise the mode search starts
from the values in the file. Parameters are matched by name, in any
order, as in MATLAB Dynare.


#### estimated_params_bounds, estimated_params_remove

*Block*: `estimated_params_bounds ;`

Replaces the bounds of parameters already declared in `estimated_params`
(`NAME, LOWER, UPPER;`, `stderr NAME, LOWER, UPPER;`, `corr NAME1,
NAME2, LOWER, UPPER;`); as in MATLAB Dynare, bounds given in
`estimated_params` are overwritten, the estimation uses them intersected
with the prior's support, and an entry that is not estimated is left
alone (Dynare.jl prints a warning). The preprocessor pinned by Dynare.jl
writes invalid JSON for negative bounds of `corr` lines.

*Block*: `estimated_params_remove ;`

Removes parameters (`NAME;`, `stderr NAME;`, `corr NAME1, NAME2;`) from
the estimated parameters; they keep their calibrated value. Removing a
parameter that is not estimated raises MATLAB's error
"estimated_params_remove: parameter NAME is not estimated." Parity test:
`test/parity/small_commands`.

### Julia functions

```@docs
covariance
```

```@docs
mode_compute!
```

```@docs
plot_priors 
```

```@docs
plot_prior_posterior 
```

```@docs
prior!
```

```@docs
rwmh_compute!
```
