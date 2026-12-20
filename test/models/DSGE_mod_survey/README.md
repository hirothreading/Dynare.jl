# Survey: which DSGE_mod models run in Dynare.jl (2026-12-20)

What this is: every one of the 68 `.mod` files of `test/models/DSGE_mod/` (snapshot of the user's
fork of DSGE_mod, written for MATLAB Dynare 6.0) was run in Dynare.jl, one Julia process per
file, to see how far each gets and why the others stop. "Runs" means *no error was raised*; it says
nothing about the numbers (no parity test is involved). The product is the ranked list of what the
port lacks (section 4).

## 1. How it was run

- Machine: the 2013 Mac Pro (`macpro`), Intel Xeon E5-2697 v2, Julia 1.13.2, preprocessor
  `DynarePreprocessor_jll` 7.0.0 (the pinned 7.0-era one), `LinearRationalExpectations` and
  `KalmanFilterTools` from the `hirothreading` forks (checked with `Pkg.status()`).
- Models were copied to a temporary folder (the only place written to; see section 7) and run there:
  `cd <model folder>; dynare("<file>.mod", "stoponerror")`, plots off (`ENV["GKSwstype"]="nul"`),
  `OPENBLAS_NUM_THREADS=2`, `JULIA_NUM_THREADS=1`, at most 6 processes at a time, a hard limit of
  120 s per process counted from the moment Dynare is loaded (a watchdog kills only that process).
  Loading Dynare took 15 to 18 s per process (144 s the very first time, which precompiled it).
- **Pass 1** (`scripts/driver.jl`, results in `pass1_results.tsv`): the checkout `~/projects/Dynare.jl`
  of the Mac Pro, commit `09cb3c0`; stops at the first error (`stoponerror`). Wall time 376 s.
  `dynare()` returns `[]` without raising on a preprocessor failure; the driver reports that as
  "preprocessor error". There were none.
- **Pass 2** (`scripts/driver2.jl`, results in `pass2_statements.tsv`): the committed source of the
  Mini at `9526315` (`git archive HEAD src ext Project.toml`, the checkout's `Manifest.toml`), in a copy under the
  temp folder, because `09cb3c0` lacks three fixes made after it (the `undef` steady-state start
  vector, the IRF column names, the variance decomposition display) and the first one decided
  whether some models failed. The driver runs the statements one by one, with the handlers of
  `parse_statements!`, **continues after a failing statement**, and evaluates each `native`
  (inline MATLAB) statement as Dynare.jl does (`dynare_parse_eval`), so every failing statement is
  seen, not only the first. Failures that follow from an earlier failure (a variable that a failed
  MATLAB line was meant to define) are labelled "cascade". Wall time 516 s.
  PATHSolver was not loadable in that project environment (it is a weak dependency; the tests load it
  from the test environment), so the two `lmmcp` models are reported as such, not run.
- Diagnosis of the steady-state failures: `scripts/diag.jl` (solves the static model by hand the way
  `solve_steady_state_!` does but shows the solver's return code), `scripts/trace.jl` (full stack
  trace), `scripts/diag_run.sh`. `scripts/orchestrate*.sh` start the processes, `scripts/analyze.py`
  builds `survey.csv` from the raw logs (not kept: they are in the temp folder).
- Static pass: the preprocessor's JSON `statements` of every model (`statements_all.json`) compared with
  the statements and options Dynare.jl handles at `9526315` (`parse_statements!`, `StochSimulOptions`,
  `ESTIMATION_OPTIONS`, `PerfectForesightOptions`, `SteadyOptions`, `CalibSmootherOptions`, OccBin
  options). Column `unsupported_commands_options` of `survey.csv` lists them per model.

## 2. Counts

Preprocessor: **0 of 68 fail** with the 7.0 preprocessor (macros, `@#include`, `steady_state_model`,
`ramsey_model`, `occbin_*`, `shock_decomposition`, `write_latex_*` are all accepted and emitted in the
JSON; Dynare.jl then lacks handlers).

Pass 1 (first stop, checkout `09cb3c0`):

| Outcome | Models |
|---|---|
| ran to the end | 3: `Born_Pfeifer_2018_MP`, `Kiyotaki_Moore_1997`, `McCandless_2008_Chapter_9` |
| stopped at inline MATLAB (`native` statement Dynare.jl cannot evaluate) | 22 |
| stopped at an unsupported command | 29: `resid` 19, `write_latex_dynamic_model` 5, `write_latex_static_model` 1, `discretionary_policy` 2, `evaluate_planner_objective` 1, `occbin_graph` 1 |
| stopped at an error inside a supported command | 13 (listed in section 3) |
| time limit (120 s) | 1: `BP2020_order_4/BP2020_CES` |
| preprocessor error | 0 |

Pass 2 (every statement, `9526315`): the same 3 models run clean (no failing statement, no failing
native). **10 more fail only on inline MATLAB**: every non-native statement runs (`Ascari_Sbordone_2014`,
`Born_Pfeifer_RM_Comment`, both `FV_et_al_2007_ABCD*`, `Gali_2008_chapter_4`, `Gali_2015_chapter_4`,
`Gali_2015_chapter_5_commitment`, `Gali_2015_chapter_7`, `Gali_2015_chapter_8`, `Hansen_1985`).
So 13 of 68 models run their model and commands; the other 55 hit something else, mostly in addition to inline MATLAB.
Blockers seen in pass 2, by number of models (a model can have several; "only" = it is the model's only
blocker once inline MATLAB is set aside):

| Blocker | Models | Only |
|---|---|---|
| inline MATLAB statements that fail to evaluate | 49 (of the 54 models that have any; 2164 `native` statements in all) | 10 |
| `resid` (statement) | 20 | 8 |
| `write_latex_dynamic_model` 18, `_static_model` 4, `_original_model` 3, `_steady_state_model` 1 | 20 (union) | 2 |
| steady state: external MATLAB file `<model>_steadystate.m` | 9 (+ `BP2020_order_4`, killed) | 2 |
| `rplot` | 6 | 1 |
| stoch_simul order 2: `UndefVarError: dynamicws` | 5 | 2 |
| perfect foresight without a prior `steady`: `MethodError perfect_foresight_initialization!` | 4 | 0 |
| steady state: partial `steady_state_model`, no `initval` | 3 | 0 |
| `shock_decomposition` | 3 | 0 |
| time limit at `stoch_simul` | 2 | 2 |
| `calib_smoother`: "vFstar is singular" | 2 | 1 |
| `estimation` option `mode_check` | 2 | 0 |
| `estimation` option `tex` | 2 | 0 |
| `evaluate_planner_objective` | 2 | 1 |
| `discretionary_policy` | 2 | 2 |
| `perfect_foresight_solver(lmmcp)` needs PATHSolver (not loadable in the project env) | 2 | 2 |
| `occbin_graph` | 2 | 2 |
| stoch_simul: LAPACK `gges` INFO=6 (`Collard_2001_example1`) | 1 | 1 |
| steady state: `steady_state_model` that assigns only parameters (`Gali_2015_chapter_6_5`) | 1 | 1 |
| steady state: unexplained (`Solow_growth_rate_changes`) | 1 | 0 |
| `estimated_params` prior shape 0 (no prior; `Ireland_2004`) | 1 | 1 |
| `estimated_params`: Beta prior with mean 1.2 rejected (`Jermann_Quadrini_2012_NK`) | 1 | 0 |
| `estimation` options `consider_only_observed`, `diffuse_filter` | 1 each | 0 |
| `prior_posterior_function` | 1 | 0 |
| "cascade" UndefVarError (variables a failed MATLAB line should have defined) | 5 | (not counted) |

Per-model detail: `survey.csv` (one row per `.mod`; columns `folder, file, outcome_pass1, stopped_at,
error, seconds, pass2_statements, pass2_native, pass2_failures, unsupported_commands_options`) and
`pass2_statements.tsv` (one row per statement).

## 3. Numerical failures and code errors (the interesting ones)

All with the full message as raised, statement and model. "Stopped" = where pass 1 stopped.

**3.1 `MethodError: Cannot convert an object of type Nothing to an object of type Float64`
in `compute_steady_state!` (`src/steady_state/SteadyState.jl`, `trends.endogenous_steady_state .= solve_steady_state!(...)`).**
14 models at `steady` or at the first `stoch_simul` (which computes the steady state); a 15th, `BP2020_order_4`, was killed by the time limit. The message is
a symptom: `dynare_nonlinear_solvers` throws `DynareNonlinearSolverFailed` when the solver's return code
is not `Success`, `solve_steady_state_!` swallows it (`catch e; @debug "Steady state computation failed"`)
and returns `nothing`; the `.=` then fails. Each takes 12 to 20 s (the retry loop of `solve_steady_state!`).
The cause differs by model; with `scripts/diag.jl` (start vector, return code of NonlinearSolve's
TrustRegion, residual at the start):

- *External `<model>_steadystate.m` file (MATLAB function): 10 models* — `Basu_Bundick_2017`, `BP2020_CES`,
  `BP2020_order_4/BP2020_CES` (killed by the time limit), `Chari_et_al_2007`, `Gali_2010`,
  `Gali_2010_calib_target`, `Ghironi_Melitz_2005`, `Jermann_Quadrini_2012_NK`,
  `Jermann_Quadrini_2012_RBC`, `RBC_baseline_welfare`. The `.mod` has neither `steady_state_model` nor
  `initval`; Dynare.jl ignores the `.m` file and solves from zeros, where the residuals are NaN/Inf
  (`log(0)`, 0/0: 1 to 26 equations non-finite at the start; return code `Unstable`; from a start of ones the solver
  also fails, `Unstable` or `Stalled`). MATLAB Dynare calls the `.m` file. Not a numerical bug; the error message is the problem.
- *Partial `steady_state_model` (some variables not set), no `initval`: 3 models* — `Gali_2015_chapter_2`
  (`nu` missing), `Jermann_1998` (`c_growth`, `i_growth`), `Sims_2012_RBC` (`z1`, `z2`, `z3`). `check_steadystate_model`
  is false, so the whole analytical block is ignored and all variables are solved numerically from zeros
  (residual NaN at the start, 6 of 12 / 11 of 27 / 5 of 13 equations). From ones the solver succeeds for
  `Gali_2015_chapter_2` (residual 1.3e-9) and not for `Sims_2012_RBC` (`MaxIters`, 3.2e-3); for `Jermann_1998`
  it throws `DomainError` at ones. MATLAB uses the analytical values and solves only for the missing ones.
- `Gali_2015_chapter_6_5`: the `steady_state_model` block only assigns the parameters `lambda_p`, `lambda_w`
  (analytical variables = 0): they are not evaluated, so one residual is NaN at the zero start.
- `Solow_model/Solow_growth_rate_changes`: not isolated. It has an `initval`; a hand run of the same solver
  from the `initval` start with the exogenous values set to zero succeeds (residual 1e-8); the run through
  `steady` fails, so it is probably the nonzero exogenous steady state of the `initval` or a path difference
  in `steady_!`. Needs a look by whoever fixes the item above.

**3.2 `stoch_simul(order=2)`: `UndefVarError: dynamicws not defined in Dynare`** (`compute_stoch_simul!`, order-2
branch of `src/perturbations.jl`, uses `dynamicws` but the argument is `ws`; a debug `@show order` is also
left in). 5 models, 6 statements: `Born_Pfeifer_2018_welfare`, `Caldara_et_al_2012`, `Gali_2008_chapter_5_commitment`,
`RBC_state_dependent_GIRF`, `SGU_2004`. Order 3 is requested by `Born_Pfeifer_RM_Comment` and passes
in 0.4 s: there is no code for order 3, so **it silently returns the first-order result**
(no error, no warning). Order 3 `Andreasen_2012_rare_disasters` and order 4 `BP2020_order_4` hit the 120 s limit
(not isolated).

**3.3 `MethodError: no method matching perfect_foresight_initialization!(::Context, ::Matrix{Union{Missing, Float64}}, ::Int64, ::String, ::Vector{Float64}, ...)`**
`perfect_foresight_solver` without a prior `steady` (`Ramsey_Cass_Koopmans`, `Solow_SS_transition`,
`Solow_nonstationary`, `Stock_SIR_2020` twice: 5 statements): `get_dynamic_terminalvalues` returns
`work.endval_endogenous` (a `Matrix{Union{Missing,Float64}}`) when the steady state is empty, and the callee wants a `Vector{Float64}`.

**3.4 `LinearAlgebra.LAPACKException(6)`**: `Collard_2001_example1`, `stoch_simul(order=1)`; from `gges!`
(FastLapackInterface) in `PolynomialMatrixEquations.gs_solver!`, via `LinearRationalExpectations.solve_g1!`.
INFO = 6 = N (N = 6 variables) means the QZ iteration failed, usually NaN/Inf in the matrices. Not
isolated whether the steady state (partial numerical solve) or the solver is at fault.

**3.5 `ErrorException: vFstar is singular`** in `calib_smoother!`: `HP_filter_missing_data` (options
`diffuse_filter`, `kalman_algo=1`, missing data) and `Chari_et_al_2007`.

**3.6 `estimated_params`**: `Ireland_2004`: `MethodError: no method matching parse_prior_distribution(::Val{0}, ::Dict{String, Any})`
(estimation without a prior, prior shape 0); `Jermann_Quadrini_2012_NK`: `Prior for eta_bar: the expectation 1.2 cannot be greater than 1, the upper bound of the Beta distribution!`
(the `.mod` sets bounds/mean that MATLAB accepts; to check).

**3.7 `perfect_foresight_solver(lmmcp)`: `You must load PATH with 'using PATHSolver'`**:
`Gali_2015_chapter_5_commitment_ZLB`, `Gali_2015_chapter_5_discretion_ZLB` (`Stock_SIR_2020` also uses `lmmcp` but stops earlier).
An environment issue of this survey, not a bug: PATHSolver was not loadable (weak dependency).

**3.8 Time limit, not isolated**: `Andreasen_2012_rare_disasters` (at `stoch_simul`, order 3),
`BP2020_order_4/BP2020_CES` (order 4, external steady-state file).

## 4. Ranked list: what supporting X unblocks

"Unblock" = models whose remaining blockers all disappear. Two rankings, because inline MATLAB
dominates and cannot be "supported" as such.

**Ranking A, as is.** Only 10 models (those that fail on inline MATLAB alone) would run if Dynare.jl skipped or
evaluated the inline MATLAB. The rest need something else first.
(Inline MATLAB found in the 54 models that have it, by number of models: `M_`/`oo_`/`options_` access 42,
plots 26, `strmatch`/`var_list_` lookups 26, `fprintf`/`disp` 20, MATLAB control flow 17,
Dynare helper functions called from MATLAB 14, `set_param_value` 13, `load`/`save` of `.mat` 7.
Most of it is post-processing: plots, tables, moments.)

**Ranking B, assuming inline MATLAB is skipped** (13 models run already; greedy: each step adds the item that
frees the most models; cumulative models that would run):

| Step | Support | Newly running | Cumulative |
|---|---|---|---|
| 0 | (inline MATLAB skipped) | | 13 |
| 1 | `resid` (a display command) | 8 | 21 |
| 2 | `write_latex_*` (4 commands, output only) | 7 | 28 |
| 3 | external `<model>_steadystate.m` (convert to `steady_state_model` or a Julia file, or give a clear error) | 7 | 35 |
| 4 | fix `stoch_simul` order 2 (`dynamicws`) | 4 | 39 |
| 5 | partial `steady_state_model` (use the analytical values) | 3 | 42 |
| 6 | `discretionary_policy` | 2 | 44 |
| 7 | the two time-limit models (order 3 and 4) | 2 | 46 |
| 8 | `evaluate_planner_objective` | 2 | 48 |
| 9 | PATHSolver for `lmmcp` (an environment fix) | 2 | 50 |
| 10 | `occbin_graph` | 2 | 52 |
| 11 | prior shape 0 (`Ireland_2004`) | 1 | 53 |
| 12 | `calib_smoother` singular `vFstar` | 1 | 54 |
| 13 | estimation `mode_check`, `consider_only_observed` | 3 | 57 |
| 14 | `Collard_2001` LAPACK failure | 1 | 58 |
| 15 | `rplot` | 1 | 59 |
| 16 | perfect foresight without `steady` | 4 | 63 |
| 17 | `Gali_2015_chapter_6_5` (parameters in `steady_state_model`), `Solow_growth_rate_changes` | 2 | 65 |
| left | the two Smets-Wouters files (`tex`, `shock_decomposition`, `prior_posterior_function`) and `Jermann_Quadrini_2012_NK` (Beta prior, `diffuse_filter`, `shock_decomposition`, ...) | 3 | 65 of 68 |

Reading it: `resid`, `write_latex_*` and `rplot` are output-only commands (a no-op or a simple version would do);
the external steady-state files and the partial `steady_state_model` are the next biggest, and are part of the
steady-state machinery; order 2 is a one-name bug; order 3 and 4 do not exist (order 3 is silently first-order).

## 5. What the models that ran proved

Dynare.jl accepted and executed, without error (nothing was compared with MATLAB):

- `Born_Pfeifer_2018_MP`: 16 `param_init`, `shocks`, `stoch_simul(order=1, irf=15)`.
- `Kiyotaki_Moore_1997`: 8 `param_init`, `shocks`, `stoch_simul(order=1, irf=12, ar=0, TeX)`; `ar` and `TeX` are ignored (see below).
- `McCandless_2008_Chapter_9`: 9 `param_init`, `steady`, `shocks`, `stoch_simul(order=1, irf=100)` twice.
- The 10 models that fail only on inline MATLAB also ran: `param_init`, `shocks`, `steady`, `check`, `stoch_simul` at order 1
  (`Born_Pfeifer_RM_Comment` at "order 3", i.e. first order), `ramsey_model` + `planner_objective` + `stoch_simul` (`Gali_2015_chapter_5_commitment`).
- Commands that ran in at least one model: `param_init`, `shocks`, `steady`, `check`, `initval`, `endval`,
  `perfect_foresight_setup` (10), `ramsey_model`, `planner_objective`, `estimated_params` (4), `occbin_constraints`,
  `occbin_setup`, `occbin_solver` (the two Guerrieri-Iacoviello models, up to `occbin_graph`), `estimated_params_init`.
  `perfect_foresight_solver` ran in 2 statements; `estimation` ran in none (every estimation model stops before or inside it).

**Silent ignores that make a "ran" result unreliable** (accepted without error or warning; CLAUDE.md section 8 asks for an error):
`stoch_simul` options `loglinear` (`Hansen_1985`, `Ghironi_Melitz_2005`; `GarciaCicco_et_al_2010` in `estimation`),
`hp_filter` (4 models), `pruning` (3), `k_order_solver` (2), `drop`, `simul_replic`, `contemporaneous_correlation`,
`conditional_variance_decomposition`, `bandpass.*`, the display options `nograph`, `nomoments`, `nocorr`,
`nofunctions`, `nodecomposition`, `TeX`, `graph_format`, `impulse_responses.plot_threshold`; `ar` (a likely bug:
the JSON key is `ar`, `StochSimulOptions` reads `nar`); `steady(solve_algo=3)`; `perfect_foresight_solver(dynatol.f)`;
`ramsey_model(instruments)`; `stoch_simul(order=3)` (first order returned); and `verbatim` blocks (7 files, MATLAB
code skipped). `periods>0` (a simulation) is accepted in 5 models, whether a simulation is produced was not checked.

## 6. Limits of this survey

- "Runs" is not "correct": no result was compared with MATLAB; silent ignores are listed above.
- The 120 s cap cut off 2 models (orders 3 and 4); the estimation models with long MCMC (`GarciaCicco_et_al_2010`
  100000 draws, `RBC_baseline_first_diff_bayesian`, `Jermann_Quadrini_2012_NK`) all stop earlier, so MCMC speed
  was never exercised.
- Inline MATLAB was evaluated with Julia's `Meta.parse` and `eval` in the `Dynare` module, as Dynare.jl does.
  A statement that evaluates may mean something else than in MATLAB (e.g. integer division, matrix syntax).
  "native ok" counts are therefore an upper bound.
- After a failing statement the later statements run on a possibly incomplete context (pass 2); a failure
  that follows from an earlier one is labelled "cascade" only for undefined variables.
- Pass 1 is the checkout `09cb3c0`; pass 2 `9526315`. They differ (steady-state fix etc.); `survey.csv` columns
  `outcome_pass1`…`error` are pass 1, `pass2_*` pass 2.
- PATHSolver and Pardiso were not loaded. Pardiso was not needed. Models using `lmmcp` are not run.
- Option support was read from the source (`ESTIMATION_OPTIONS` etc.), not tested option by option;
  supported options were not checked for correct values.
- Data files (`.mat`, `.xls`, `.m`) of the estimation models were not tried: no estimation model reached `estimation` with
  its data except `Smets_Wouters_2007` (stops at `tex`).
- One run per model and pass: a flaky failure would show only once (the `undef` start vector was the known flaky one and is fixed in
  `9526315`).

## 7. Files and where the raw logs are

- Raw logs and the working copy: on the Mac Pro, `/var/folders/mz/p81506zd3597x8ljv27t69hh0000gn/T/tmp.NQ75xk8Ec2/`
  (`logs/` pass 1, `logs3/` pass 2, `diag/`, `DSGE_mod/` the copy with the Dynare output folders, `Dynare.jl_head/`
  the `9526315` source). Left in place.
- In this folder: `README.md`, `survey.csv`, `pass1_results.tsv`, `pass2_statements.tsv`, `statements_all.json`
  (the preprocessor's statements for the 68 models), `list.txt`, `scripts/`.
- For git: `*.csv`, `*.json` and `test/models/*.jl` are ignored by `.gitignore`, so
  `git add -f survey.csv statements_all.json scripts/driver.jl scripts/driver2.jl scripts/diag.jl scripts/trace.jl`.
  The other files are not ignored.
- The scripts are the ones used; `analyze.py` and the shell scripts contain the scratch paths of this session.
