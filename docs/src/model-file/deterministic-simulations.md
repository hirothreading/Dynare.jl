When the framework is deterministic, Dynare can be used for models with
the assumption of perfect foresight. The system is supposed
to be in a given state before a period `1` (often a steady state) 
when the news of a
contemporaneous or of a future shock is learned by the agents in the
model. The purpose of the simulation is to describe the reaction in
anticipation of, then in reaction to the shock, until the system returns
to equilibrium. This return
to equilibrium is only an asymptotic phenomenon, which one must
approximate by an horizon of simulation far enough in the future.
Another exercise for which Dynare is well suited is to study the
transition path to a new equilibrium following a permanent shock. For
deterministic simulations, the numerical problem consists of solving a
nonlinear system of simultaneous equations in `n` endogenous variables
in `T` periods. Dynare uses a Newton-type method to
solve the simultaneous equation system. Because the resulting Jacobian
is in the order of `n` by `T` and hence will be very large for long
simulations with many variables, Dynare makes use of the sparse matrix
code .

### Dynare commands

#### perfect\_foresight\_setup
*Command*: `perfect\_foresight\_setup;`

*Command*: `perfect\_foresight\_setup (OPTIONS...);`

Prepares a perfect foresight simulation, by extracting the information
in the `initval`, `endval` and `shocks` blocks and converting them into
simulation paths for exogenous and endogenous variables.

This command must always be called before running the simulation with
`perfect\_foresight\_solver`.

##### Options

- `periods = INTEGER`

Number of periods of the simulation.

- `datafile = FILENAME`

Used to specify path for all endogenous and exogenous variables. Dynare.jl reads a CSV file
(`FILENAME.csv`, one column per variable, one row per period from the initial period to the
terminal one).

- `first_simulation_period = DATE`, `last_simulation_period = DATE`

The simulation periods given as dates (instead of `periods`); shocks may then be dated.

- `endval_steady`

Computes the terminal steady state from the `endval` values before the simulation.

- `endval_steady_nocheck`

With `endval_steady`, doesn't check the terminal steady state given by a `steady_state_model`
block (not accepted by the preprocessor version Dynare.jl uses).

Without a `steady` command, the terminal condition is the point given by `initval` (or
`endval`); as in MATLAB Dynare, it must then be a steady state.

##### Output

The paths for the exogenous variables are stored into `context.results.model_resultst[1].simulations`.

The initial and terminal conditions for the endogenous variables and the
initial guess for the path of endogenous variables are stored into
`context.results.model_results[1].simulations`.

#### perfect\_foresight\_solver

*Command*: `perfect\_foresight\_solver ;`

*Command*: `perfect\_foresight\_solver (OPTIONS...);`

Computes the perfect foresight (or deterministic) simulation of the
model.

Note that `perfect\_foresight\_setup` must be called before this command,
in order to setup the environment for the simulation.

##### Options

- `maxit = INTEGER`

Determines the maximum number of iterations used in the non-linear
solver. The default value of `maxit` is `50`.

- `tolf = DOUBLE`

Convergence criterion for termination based on the function value.
Iteration will cease when it proves impossible to improve the function
value by more than `tolf`. Default: `1e-5`

- `tolx = DOUBLE`

Convergence criterion for termination based on the change in the
function argument. Iteration will cease when the solver attempts to take
a step that is smaller than `tolx`. Default: `1e-5`

- `noprint`

Don't print anything. Useful for loops.

- `print`

Print results (opposite of `noprint`).

- `lmmcp`

Solves mixed complementarity problems (the term refers to the LMMCP solver (_Kanzow and Petra, 2004_),
that is used by DynareMatlab.  DynareJulia uses the PATHSovler package)

- `stack_solve_algo = INTEGER`

`0` (default), `8`, `9`, `10`: Newton's method on the stacked system with a direct sparse linear
solver (as MATLAB Dynare's `sim1.m`); `1`, `6`: the same Newton steps, stopping on `tolx` (as
`sim1_lbj.m`); `7`: the stacked system solved with the nonlinear solver of `solve_algo`. `2` and
`3` (iterative linear solvers, with their options `preconditioner`, `iter_tol`, `iter_maxit`,
`gmres_restart`, `block_diagonal_lu_*`), `4` and `5` raise an error.

- `solve_algo = INTEGER`

Nonlinear solver used with `stack_solve_algo = 7` and for purely backward, forward or static
models (see `steady`).

- `no_homotopy`, `homotopy_initial_step_size`, `homotopy_min_step_size`,
  `homotopy_step_size_increase_success_count`, `homotopy_linearization_fallback`,
  `homotopy_marginal_linearization_fallback`, `homotopy_max_completion_share`,
  `homotopy_exclude_varexo`

When the simulation fails, the shocks are scaled down and increased step by step (homotopy), as in
MATLAB Dynare 7.2; these options control it as documented in the Dynare manual.

- `linear_approximation`

Solves the model linearized at the terminal steady state.

- `robust_lin_solve`, `allow_nonfinite_values`, `check_jacobian_singularity`

As in MATLAB Dynare.

- `steady_solve_algo`, `steady_tolf`, `steady_tolx`, `steady_maxit`, `steady_markowitz`

Options of the terminal steady-state computation (`endval_steady`).

- `markowitz`, `minimal_solving_periods`

Accepted; without effect (MATLAB uses them only with `bytecode`).

- `endogenous_terminal_period`

The number of periods is not constant across Newton iterations when
solving the perfect foresight model. The size of the nonlinear system of
equations is reduced by removing the portion of the paths (and
associated equations) for which the solution has already been identified
(up to the tolerance parameter). This strategy can be interpreted as a
mix of the shooting and relaxation approaches. Note that round off
errors are more important with this mixed strategy (user should check
the reported value of the maximum absolute error). Only available with
option `stack_solve_algo==0`.

##### Results

`Dynare.deterministic_simulation(context)` returns the status, the largest residual, the number
of Newton iterations, the homotopy iterations and completion share, and the simulated paths. A
failed simulation prints "Failed to solve perfect foresight model" and has `status = false`.

#### simul

*Command*: `simul (OPTIONS...);`

Deprecated: `perfect_foresight_setup` followed by `perfect_foresight_solver` with the same
options.

#### perfect\_foresight\_with\_expectation\_errors\_setup, perfect\_foresight\_with\_expectation\_errors\_solver

*Command*: `perfect_foresight_with_expectation_errors_setup (OPTIONS...);`

*Command*: `perfect_foresight_with_expectation_errors_solver (OPTIONS...);`

Simulations where shocks (`shocks(learnt_in = INTEGER|DATE)`, `mshocks(learnt_in = ...)`) and
terminal conditions (`endval(learnt_in = INTEGER|DATE)`, with `=`, `+=` or `*=`) are learnt in
later periods: one perfect foresight problem per informational period in which the information
changes, the terminal steady state being recomputed each time (MATLAB Dynare 7.2's algorithm).
The expected paths are stored in `context.workspaces[:pfwee]` (`shocks_info[exo, real period,
informational period]`, `terminal_info[exo, informational period]`, as MATLAB's `oo_.pfwee`).

Options of the setup: `periods`, `first_simulation_period`, `last_simulation_period` (needed
when periods or `learnt_in` are dates), `datafile = FILENAME` (a CSV file in the format of the
Dynare manual: exogenous names on the first line, informational periods on the second, one line
per period and the terminal condition; the first column is ignored), `endval_steady_nocheck`
(rejected by the pinned 7.0 preprocessor). Options of the solver: those of
`perfect_foresight_solver`, and `constant_simulation_length` (every problem has `periods`
periods; not with `last_simulation_period`). Not supported: the `shock_paths` and
`perfect_foresight_controlled_paths` blocks, and `homotopy_marginal_linearization_fallback` when
the homotopy share is incomplete after the first informational period.

#### extended\_path

*Command*: `extended_path (OPTIONS...);`

Extended path (Fair and Taylor) and stochastic extended path, as MATLAB Dynare 7.2: in each
simulated period, a perfect foresight problem of `solver_periods` periods with that period's
shock (drawn from `N(0, Sigma_e)`), from the previous period's values; the first period of the
solution is kept. With `order = S > 0`, the expectations over the next `S` periods are
integrated over the shocks (a tree of future paths), and the stacked problem is solved with
MATLAB's trust-region solver (`solve_algo = 9`). The result is in
`context.workspaces[:extended_path]` (`status`, `endo_simul`, `exo_simul`) and in the
simulations of the context. `Dynare.extended_path_simulation!(context; periods,
solver_periods, order, shocks, ...)` replays given shocks.

Options: `periods` (mandatory), `solver_periods` (default 200), `order` (default 0),
`integration = tensor_gaussian_quadrature | stroud | unscented`,
`number_of_quadrature_nodes = INTEGER` (odd, default 5), `tree = perfect | sparse`, `hybrid`
(= 2: half of the constant of the second-order decision rule added to the expected values of the
last period of the tree; `hybrid = 1` has no effect, as in MATLAB; larger values raise an error), `use_first_order_solution` (the first-order
simulation is the initial guess, and with `tree = perfect` also gives the terminal condition, as
in MATLAB), `lmmcp` (order 0; needs PATHSolver; ignored at order > 0, as in MATLAB). Initial
condition: `histval`, otherwise the steady state. When a period fails at order 0, MATLAB's
`extended_path_homotopy` is used (note that, as in MATLAB, a successful homotopy keeps the
solution of its last step before the full shock); at order > 0 there is no homotopy. If a period
fails, the simulation stops (`status = false`) and the later periods are NaN. Purely
backward-looking models are not supported yet.

#### Remark
    Be careful when employing auxiliary variables in the context of perfect
    foresight computations. The same model may work for stochastic
    simulations, but fail for perfect foresight simulations. The issue
    arises when an equation suddenly only contains variables dated `t+1` (or
    `t-1` for that matter). In this case, the derivative in the last (first)
    period with respect to all variables will be 0, rendering the stacked
    Jacobian singular.

##### Example

Consider the following specification of an Euler equation with log
utility:

```
Lambda = beta*C(-1)/C;
Lambda(+1)*R(+1)= 1;
```

Clearly, the derivative of the second equation with respect to all
endogenous variables at time `t` is zero, causing
`perfect_foresight_solver` to generally fail. This is due to the use
of the Lagrange multiplier `Lambda` as an auxiliary variable. Instead,
employing the identical

```
beta*C/C(+1)*R(+1)= 1;
```

will work.


### Julia function
```@docs
perfect_foresight!
```

##### Output

The simulated endogenous variables are available in
`context.results.model_results[1].simulations`. This is a vector of
`AxisArrayTable`, one for each simulations stored in `context`. Each
`AxisArrayTable` contains the trajectories for endogenous and
exogenous variables

### Solving mixed complementarity problems

requires a particular model setup as the goal is to get rid of any
min/max operators and complementary slackness conditions that might
introduce a singularity into the Jacobian. This is done by attaching an
equation tag (see `model-decl`) with the
`mcp` keyword to affected equations. The format of the `mcp` tag is
```
[mcp = 'VARIABBLENAME OP CONSTANT']
```
where VARIABLENAME is an endogenous variable and OP is either `>` or `<`.
For complicated occasionally binding constraints, it may be necessary
to declare a new endogenous variable.

This tag states that the equation
to which the tag is attached has to hold unless the expression within
the tag is binding. For instance, a ZLB on the nominal interest rate
would be specified as follows in the model block:

```
    model;
       ...
       [mcp = 'r > -1.94478']
       r = rho*r(-1) + (1-rho)*(gpi*Infl+gy*YGap) + e;
       ...
    end;
```

where  `r` is the nominal interest rate in deviation from the steady state.
This construct implies that the Taylor rule is operative, unless the
implied interest rate `r<=-1.94478`, in which case the `r` is fixed at
`-1.94478`. This is equavalant to

```math
(r_t > -1.94478)\;\; \bot\;\; r_t = \rho r_{t-1} + (1-\rho) (g_\pi Infl_t+g_y YGap_t) + e_t
```

By restricting the value of `r` coming out of this equation,
the `mcp` tag also avoids using `max(r,-1.94478)` for other occurrences
of `r` in the rest of the model. It is important to keep in mind that,
because the `mcp` tag effectively replaces a complementary slackness
condition, it cannot be simply attached to any equation.

Note that in the current implementation, the content of the `mcp`
equation tag is not parsed by the preprocessor. The inequalities must
therefore be as simple as possible: an endogenous variable, followed by
a relational operator, followed by a number (not a variable, parameter
or expression).


