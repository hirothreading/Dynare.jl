

In a stochastic context, Dynare computes one or several simulations
corresponding to a random draw of the shocks.

The main algorithm for solving stochastic models relies on a Taylor
approximation, up to second order, of the solution function (see
[judd1996](@cite),   [collardhigherorder2001](@cite), and [schmittgrohesolving2004](@cite)). The details of the Dynare implementation of the
first order solution are given in [villemot_solving_2011](@cite). Such a solution is
computed using the `stoch_simul` command.

### Dynare commands

#### stoch\_simul

*Command*: `stoch_simul;

*Command*: `stoch_simul (OPTIONS...);

Solves a stochastic (i.e. rational expectations) model, using
perturbation techniques.

More precisely, `stoch_simul` computes a Taylor approximation of the
model around the deterministic steady state and solves of the the
decision and transition functions for the approximated model. Using
this, it computes impulse response functions and various descriptive
statistics (moments, variance decomposition, correlation and
autocorrelation coefficients). For correlated shocks, the variance
decomposition is computed as in the VAR literature through a Cholesky
decomposition of the covariance matrix of the exogenous variables. When
the shocks are correlated, the variance decomposition depends upon the
order of the variables in the `varexo` command.

The IRFs are computed as the difference between the trajectory of a
variable following a shock at the beginning of period `1` and its steady
state value. More details on the computation of IRFs can be found at
[https://archives.dynare.org/DynareWiki/IrFs](https://archives.dynare.org/DynareWiki/IrFs).

Variance decomposition, correlation, autocorrelation are only displayed
for variables with strictly positive variance. Impulse response
functions are only plotted for variables with response larger than
$10^{-10}$.

Variance decomposition is computed relative to the sum of the
contribution of each shock. Normally, this is of course equal to
aggregate variance, but if a model generates very large variances, it
may happen that, due to numerical error, the two differ by a significant
amount. Dynare issues a warning if the maximum relative difference
between the sum of the contribution of each shock and aggregate variance
is larger than `0.01%`.

The covariance matrix of the shocks is specified with the `shocks`
command (see `shocks-exo`).

##### Options

The options of the Dynare 7.2 manual. Options that Dynare.jl doesn't support raise an error.

- `order = INTEGER`: order of the Taylor approximation, 1, 2 or 3. Default: `2` (the
  preprocessor writes `order = 2` for a bare `stoch_simul;`). A model with a zero Hessian is solved
  at order 1. Orders 2 and 3 use the versions of QuasiTriangular.jl and KOrderPerturbations.jl
  pinned in this fork's `Project.toml` (`[sources]`, read by Julia 1.11 and later); with the
  registered versions of those packages, `order = 2` and `order = 3` raise an error. Orders above
  3 raise an error.
- `pruning`: prune the simulations, IRFs and theoretical moments at order 2 and 3.
- `k_order_solver`: accepted (Dynare.jl always uses KOrderPerturbations.jl at order 2 and 3).
- `periods = INTEGER`: if different from zero, simulated moments are computed instead of
  theoretical moments, on a simulation of `periods` periods. Default: `0`.
- `drop = INTEGER`: number of initial periods of the simulation left out of the simulated moments,
  and burn-in of the IRFs at order 2 and 3. Default: `100`.
- `replic = INTEGER`: number of simulations of the generalised IRFs at order 2 and 3. Default: `50`.
- `simul_replic = INTEGER`: only `1` (other values raise an error).
- `irf = INTEGER`: number of periods of the IRFs; `0`: no IRF. Default: `40`.
- `irf_shocks = ( VARIABLE_NAME [[,] VARIABLE_NAME ...] )`: the shocks of the IRFs. Default: all.
- `relative_irf`: IRFs in percent of the size of the shock (order 1), or to a shock of 0.01 (order 2, 3).
- `irf_plot_threshold = DOUBLE`: IRFs below this value are not plotted. Default: `1e-10`.
- `ar = INTEGER`: order of the autocorrelation coefficients. Default: `5`.
- `hp_filter = DOUBLE`: HP filter of the moments (theoretical moments: order 1 only).
- `one_sided_hp_filter = DOUBLE`: one-sided HP filter (simulated moments only).
- `bandpass_filter`, `bandpass_filter = [HIGHEST_PERIODICITY LOWEST_PERIODICITY]`: band-pass filter
  (theoretical moments at order 1; Baxter-King filter of simulated moments). Default band: `[6 32]`.
- `filtered_theoretical_moments_grid = INTEGER`: grid of the filtered theoretical moments and of the
  spectral density. Default: `512`.
- `spectral_density`: theoretical spectral density (order 1).
- `contemporaneous_correlation`: store the correlation matrix.
- `conditional_variance_decomposition = INTEGER | [INTEGER1 INTEGER2 ...]`: horizons of the
  conditional variance decomposition (order 1, and order 2 with pruning).
- `nocorr`, `nodecomposition`, `nofunctions`, `nomoments`, `nomodelsummary`, `noprint`/`print`,
  `nograph`/`graph`, `nodisplay`: what is computed, printed and plotted.
- `graph_format = FORMAT | ( FORMAT, FORMAT... )`: formats of the IRF plots (MATLAB's default `eps` gives PNG files).
- `dr_display_tol = DOUBLE`: accepted (display).
- `loglinear`: log-linear approximation (order 1): results for the logarithms of the variables.
- `dr = default | cycle_reduction`; `dr_cycle_reduction_tol`, `dr_cycle_reduction_maxiter`;
  `qz_criterium`. `dr = logarithmic_reduction`, `dr = aim`, `qz_zero_threshold`, `solve_algo`,
  `partial_information` and `tex` raise an error.
- `nonstationary` (Dynare.jl only): declares the model as nonstationary.
- The variables after the options (`stoch_simul(order = 1) y c;`) restrict the moments and IRFs to
  these variables.

##### Output

`context.results.model_results[1].stoch_simul` (`StochSimulResults`) holds the decision rule in the
layout of MATLAB's `oo_.dr` (`dr`: `ghx`, `ghu`, `ghxx`, `ghxu`, `ghuu`, `ghs2`, `ghxxx`, ...,
`g_0`..`g_3`, `order_var`, `state_var`, `ys`), the theoretical moments (`theoretical_moments`: mean,
variance, autocorrelations, correlations, variance decompositions) or the simulated moments
(`simulated_moments`, also skewness and kurtosis), the shocks and paths of the simulation
(`exo_simul`, `endo_simul`) and the spectral density. IRFs are in
`context.results.model_results[1].irfs` (one table per shock), simulations also in
`context.results.model_results[1].simulations`.

With deterministic exogenous variables (`varexo_det`), at order 1 `dr.ghud[k]` (MATLAB's
`oo_.dr.ghud{k}`) is the derivative of the decision rule with respect to their values `k - 1`
periods ahead, for `k` up to `dr.exo_det_length`, the last period of the deterministic shocks of
the `shocks` blocks; the moments, IRFs and simulations are those of the stochastic shocks, as in
MATLAB. `varexo_det` at order 2 or 3 and with `loglinear` raises an error.


The derivatives of the approximated solution function are availabe in the
vector of matrices `context.results.model_results[1].solution_derivatives`.
The first element contains the matrix of first order derivatives. The second
element, the matrix of second order derivatives.

The matrix of first order derivatives is a ``n x (n_s + n_x + 1)`` matrix where `n` is the number
of endogenous variables, ``n_s``, the number of state variables (variables appearing in the model with a lag), and ``n_x``, the number of exogenous variables. An element of this matrix is
```math
\begin{align*}
X_{i,j} &= \frac{\partial g_i}{\partial y_j},\;\;j=1,\ldots,n_s\\
X_{i,n_s+j} &= \frac{\partial g_i}{\partial x_j},\;\;j=1,\ldots,n_x\\
X_{i,n_s+n_k+1} &= \frac{\partial g_i}{\partial \sigma} = 0
\end{align*}
```
where ``g_i`` is the solution function for variable `i`, `y`, the vector of endogenous variables, `x`, the vector en exogenous variables and ``\sigma`` the stochastic scale of the model. Note that at first order, this derivative is alwasy equal to zero. 

The matrix of second order derivatives is ``n \times n^2`` matrix where each column contains derivatives with respect to a pair of endogenous variables
  -  eigenvalues::Vector{Complex{Float64}}
  -  g1::Matrix{Float64}  # full approximation
  -  gs1::Matrix{Float64} # state transition matrices: states x states
  -  hs1::Matrix{Float64} # states x shocks
  -  gns1::Matrix{Float64} # non states x states
  -  hns1::Matrix{Float64} # non states x shocsks
  -  g1_1::SubArray{Float64, 2, Matrix{Float64},
     Tuple{Base.Slice{Base.OneTo{Int}}, UnitRange{Int}}, true}	 # solution first order derivatives w.r. to state variables
  -  g1_2::SubArray{Float64, 2, Matrix{Float64},
     Tuple{Base.Slice{Base.OneTo{Int}}, UnitRange{Int}}, true}   # solution first order derivatives w.r. to current exogenous variables
  -  endogenous_variance::Matrix{Float64}
  -  stationary_variables::Vector{Bool}


##### Example 1

```
shocks;
var e;
stderr 0.0348;
end;

stoch_simul;
```

Performs the simulation of the 1st-order approximation of a model with
a single stochastic shock `e`, with a standard error of `0.0348`.

###### Example 2

```
    stoch_simul(irf=60);
```

Performs the simulation of a model and displays impulse response
functions on 60 periods.

#### set\_dynare\_seed

*Command*: `set_dynare_seed (INTEGER)`, `set_dynare_seed ('default')`,
`set_dynare_seed ('clock')`, `set_dynare_seed ('reset')`,
`set_dynare_seed ('ALGORITHM', INTEGER)`

Seeds Julia's default random number generator (`Random.default_rng()`),
from which Dynare.jl's simulations, IRFs and forecasts draw, so that runs
are reproducible (with several threads, each MCMC chain gets its own
stream from it, so the proposals and acceptance draws of the chains are
the same serially and in parallel). The forms are
MATLAB Dynare's: an integer seed; `'default'` (seed 0); `'clock'` (a seed
from the clock); `'reset'` (the last seed again: the draws restart);
`('ALGORITHM', INTEGER)` with one of MATLAB's algorithm names
(`mcg16807`, `mlfg6331_64`, `mrg32k3a`, `mt19937ar`, `shr3cong`,
`swb2712`; each gives other draws). **The random numbers are not MATLAB's**
(different generators): results that depend on random draws can only be
compared with MATLAB statistically. As in MATLAB Dynare, each run
(`dynare`, `@dynare`) starts from the same seed, `set_dynare_seed('default')`,
before the statements of the `.mod` file: two runs of the same file give
the same draws, whatever was drawn before. To get other draws at each run,
put `set_dynare_seed('clock')` (or another seed) in the `.mod` file.
Functions called afterwards on a context (not through `dynare`) do not
reseed: they draw from the generator as it is.
One exception, as in MATLAB Dynare: every `extended_path` command (and
`extended_path_simulation!`) resets the generator to seed 0 before it
draws its shocks, whatever `set_dynare_seed` set before.

#### dsample

*Command*: `dsample INTEGER [INTEGER];`

As MATLAB Dynare: sets the sample (periods of the last simulation) used by
`Dynare.dyn2vec(context, name)` (MATLAB's `dyn2vec`); nothing else uses it.
An argument larger than the number of simulated periods raises MATLAB's
error.

### Julia function
```@docs
localapproximation!
```

### First-order approximation

The approximation has the stylized form:
```math
y_t = y^s + A \phi(y_{t-1}) + B u_t
```

where $y^s$ is the steady state value of $y$ and
$\phi(y_{t-1})=y_{t-1}-y^s$. Matrices of coefficients $A$ and $B$ are
computed by Dynare.


### Second-order approximation

The approximation has the form:
```math
y_t = y^s + 0.5 \Delta^2 + A \phi(y_{t-1}) + B u_t + 0.5 C
(\phi(y_{t-1})\otimes \phi(y_{t-1})) + 0.5 D (u_t \otimes u_t) + E
(\phi(y_{t-1}) \otimes u_t)
```

where $y^s$ is the steady state value of $y$, $\phi(y_{t-1})=y_{t-1}-y^s$, and
$\Delta^2$ is the shift effect of the variance of future
shocks. Matrices of coefficients $A$, $B$, $C$, $D$ and $E$ are
computed by Dynare. 


