# Dynare.jl: a port towards MATLAB Dynare 7.2

This is a fork of [DynareJulia/Dynare.jl](https://github.com/DynareJulia/Dynare.jl), the Julia
rewrite of [Dynare](https://www.dynare.org). The fork extends Dynare.jl so that it runs the same
`.mod` files as MATLAB Dynare **7.2** and gives the same results, and is faster where it matters.
The main interest is fast estimation of models with occasionally binding constraints (OccBin).

**Work in progress.** A command counts as ported only when a parity test passes: the same `.mod`
file run in MATLAB Dynare 7.2 and in Dynare.jl agrees within a stated tolerance.
[`PORTING_STATUS.md`](PORTING_STATUS.md) lists every command and block of the Dynare 7.2 manual
with its status, its parity test and the known differences from MATLAB.

This fork is not registered and is not part of the DynareJulia organisation. Please don't report
its problems to the DynareJulia repositories.

## Requirements

- Julia 1.11 or later, 64 bit. The test suite passes under Julia 1.12 on Apple silicon and under
  Julia 1.13 and 1.10 on Intel (macOS, 2026-12-23).
- Julia 1.10 also works, but it ignores the `[sources]` table of `Project.toml`: add the four
  forked packages listed there by hand, at the commits the table gives.
- MATLAB and Dynare are **not** needed, neither to run models nor to run the tests.

## Installation

The fork depends on forks of four DynareJulia packages (LinearRationalExpectations,
KOrderPerturbations, KalmanFilterTools, QuasiTriangular), pinned by commit in the `[sources]`
table of `Project.toml`. Julia reads that table only for the active project, so use a clone of
this repository as the project:

```
git clone https://github.com/hirothreading/Dynare.jl.git
cd Dynare.jl
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

`pkg"add Dynare"` installs the registered upstream package, not this fork.

## Running Dynare

From the `Dynare.jl` folder, with `julia --project=.`:

```
using Dynare
context = @dynare "./test/models/example1/example1.mod";
```

The results are in the `context` structure (not in MATLAB's `oo_`, `M_` and `options_`).

Start Julia with several threads (`julia --project=. --threads=4`) to run MCMC chains and the
finite differences of the optimisers and of the Hessian in parallel. The results are the same as
with one thread.

## What is ported

The complete table is in [`PORTING_STATUS.md`](PORTING_STATUS.md). In short:

| Area | Commands and blocks |
|---|---|
| Steady state and checks | `steady`, `steady_state_model`, `check`, `resid`, `initval`, `endval`, `histval`, `initval_file`, `histval_file` |
| Stochastic simulation | `stoch_simul` at orders 1, 2 and 3 (decision rules, theoretical and simulated moments, variance decompositions, IRFs, pruning, filters), `varexo_det` at orders 1 and 2, `shocks`, `mshocks` |
| Deterministic simulation | `perfect_foresight_setup`, `perfect_foresight_solver`, the two `perfect_foresight_with_expectation_errors` commands, `extended_path` |
| OccBin | `occbin_constraints`, `occbin_setup`, `occbin_solver`, `occbin_graph`, `occbin_write_regimes`; the piecewise Kalman filter and the inversion filter for the likelihood, and both OccBin smoothers |
| Estimation | `estimation`: posterior mode with `newrat` and `csminwel`, Hessian and Laplace approximation, random-walk Metropolis-Hastings with MATLAB's convergence diagnostics, smoother, forecasts, `bayesian_irf`, `moments_varendo`, graphs; `mode_file` reads MATLAB's `_mode.mat` files; `estimated_params_bounds`, `estimated_params_remove`, `observation_trends` |
| Smoother and decompositions | `calib_smoother`, `smoother2histval`, `shock_decomposition`, `realtime_shock_decomposition`, `initial_condition_decomposition`, `squeeze_shock_decomposition`, `shock_groups`, `plot_shock_decomposition` |
| Forecasts | `forecast`, `conditional_forecast`, `conditional_forecast_paths`, `plot_conditional_forecast` |
| Optimal policy | `ramsey_model`, `ramsey_policy`, `ramsey_constraints`, `planner_objective`, `evaluate_planner_objective` (orders 1 and 2, perfect foresight), `discretionary_policy`, `osr` with `osr_params`, `osr_params_bounds` and `optim_weights` |
| Around estimation | `heteroskedastic_shocks` (also with OccBin's piecewise Kalman filter), `model_comparison`, `bvar_density`, `bvar_irf`, `bvar_forecast`; the mode search with every optimizer of Dynare's own code (`mode_compute` 2, 4, 5, 8, 9, 101) |
| Model information and output | `model_info`, `model_diagnostics`, the `write_latex_*` commands and `collect_latex_files`, `rplot`, `dynatype`, `dynasave`, `save_params_and_steady_state`, `load_params_and_steady_state` |
| Other | `set_dynare_seed`, `dsample`, `homotopy_setup` |

Some of these are still marked `partial` in the status file: they work and have parity tests, but
an option or a branch is not covered yet.

Not ported, among others: `method_of_moments`, `identification`, `sensitivity`, the
Markov-switching commands, the heterogeneity commands, `var_model` and `pac_model`. An unsupported
command stops with an error, and so does an unsupported
option of a supported command: nothing is silently ignored.

## How the results are checked

- Each parity test is in `test/parity/<feature>/`, with the `.mod` files, the MATLAB script that
  ran Dynare 7.2 and wrote the expected values, the fixtures, and a note of the machine and
  tolerance. No expected value is typed by hand.
- The usual tolerance is `|Dynare.jl - MATLAB| <= 1e-9 * max(1, |MATLAB|)`.
- Random output (simulations, MCMC) is compared either by replaying MATLAB's draws or
  statistically, because MATLAB and Julia use different random number generators.
- The reference models are Smets and Wouters (2007) for general functionality and Dynare 7.2's
  `NKM.mod` for OccBin estimation. `test/models/DSGE_mod/` holds 68 published models, and
  `test/parity/dsge_mod_sweep` compares the decision rules of the 54 comparable ones at orders 1
  to 3.
- Run the whole suite with `julia --project=. -e 'using Pkg; Pkg.test()'`.
- Timings against MATLAB, with the protocol, are in
  [`benchmark/RESULTS.md`](benchmark/RESULTS.md).

## Differences from MATLAB Dynare worth knowing

- MATLAB statements written in a `.mod` file are not executed. A few lines are recognised, for
  example `options_.riccati_tol = <value>;` and `options_.occbin.smoother.plot = false;`.
- Draws don't match MATLAB's draw for draw (different random number generators).
- `occbin_write_regimes` writes a CSV file instead of an Excel file.
- Where MATLAB Dynare 7.2 has a bug, the status file says whether Dynare.jl gives MATLAB's
  result, the intended one, or an error (section "Known discrepancies").

## Preprocessor

`.mod` files are parsed by the Dynare preprocessor, as in MATLAB Dynare. The package uses the
build of `DynarePreprocessor_jll` (`~7.0.0`), which predates Dynare 7.0: it rejects some options
of Dynare 7.x. To use another preprocessor binary, for example the one shipped with Dynare 7.2,
set the environment variable `DYNARE_PREPROCESSOR` to its path. The differences between the two
are listed in the status file.

## Output

1. The `context` structure is saved in
   `<path to modfile>/<modfilename>/output/<modfilename>.jls`. It can be loaded with
   ```
   using Serialization
   DD = Serialization.deserialize("<path to modfile>/<modfilename>/output/<modfilename>.jls")
   ```
1. Graphs are saved in `<path to modfile>/<modfilename>/graphs`.
1. A log of the session is kept in `<filename>.log`.

## Documentation

The documentation of upstream Dynare.jl is at https://DynareJulia.github.io/Dynare.jl. It doesn't
cover what this fork adds; some pages under `docs/src/` of this repository are updated. For the
meaning of commands and options, see the
[Dynare 7.2 reference manual](https://www.dynare.org/manual/).

## Extensions

1. PATH algorithm for MCP problems. Load PATHSolver before running Dynare (once per Julia
   session):
   ```
   pkg"add PATHSolver"
   using PATHSolver
   context = @dynare ...
   ```
1. PARDISO is a high-performance solver for very large sparse linear systems. It can be used for
   perfect foresight simulation of very large models. Load Pardiso before running Dynare (once
   per Julia session):
   ```
   pkg"add Pardiso"
   using Pardiso
   context = @dynare ...
   ```
   Pardiso needs MKL, which macOS lacks: there, requesting this solver raises an error.

## PATH licence

Dynare uses the PATH software by S. Dirkse, M.C. Ferris and T. Munson
(https://pages.cs.wisc.edu/~ferris/path.html), as provided by
[PATHSolver.jl](https://github.com/chkwon/PATHSolver.jl), to solve perfect foresight models with
occasionally binding constraints.

To use it, add the free licence available at https://pages.cs.wisc.edu/~ferris/path/LICENSE to
your file `~/.julia/config/startup.jl`:

> ENV["PATH_LICENSE_STRING"] = "*licence number provided in the above link*"

### Under Windows
1. Create a new folder in your `.julia` directory called `config`
1. In the `.julia\config` folder create a new text file: `Right click → New → Text Document`
1. Inside the new text document, type:

> ENV["PATH_LICENSE_STRING"] = "*licence number provided in the above link*"

1. In the text document, go `File → Save as`
1. In the dropdown `Save as type` option at the bottom of the pop-up window select `All files`
1. In the field `File name` write `startup.jl`
1. Press `Save`

### In VS Code
1. Go to `File → Open Folder`, navigate through your folders and choose the one where you want
   to create the `startup.jl` file
1. Go to `File → New Text File`
1. In the new text file, type

> ENV["PATH_LICENSE_STRING"] = "*licence number provided in the above link*"

1. Go to `File → Save`
1. In the dropdown `Save as type` option at the bottom of the pop-up window select `All files`
1. In the field `File name` write `startup.jl`
1. Press `Save`

## Licence and credits

Dynare.jl and Dynare are free software under the GNU General Public License, version 3 or later
(see [`LICENSE.md`](LICENSE.md)). Dynare.jl is written by the Dynare Team
(https://github.com/DynareJulia); the routines this fork adds are ported from the MATLAB code of
Dynare 7.2, copyright the Dynare Team, and each names the file it comes from.

Upstream Dynare.jl is sponsored by Banque de France and DSGE-net.
