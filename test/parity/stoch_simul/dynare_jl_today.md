# What Dynare.jl does today for `stoch_simul` (static reading, 2026-12-21)

Read from `src/perturbations.jl`, `src/simulations.jl` and `src/DynareParser.jl` on branch
`occbin-smoother` (commit 1cb1585 plus the uncommitted working tree). **No Julia was run**; where the
code does not settle a question the entry says *unclear*. Line numbers are those of that tree.
The MATLAB side of every item is in `README.md` (outputs) and the fixtures of this folder.

## 1. Entry point and option parsing

- `src/DynareParser.jl:335-339`: the JSON statement `stoch_simul` calls `stoch_simul!(context, field)`
  and sets `modfileinfo.has_stoch_simul`. The `symbol_list` of the statement (the variables after the
  options, e.g. `stoch_simul(order=2) c k;`) is **not read** anywhere: results are always for all variables.
- `src/perturbations.jl:398-406` `stoch_simul!`: builds `StochSimulOptions(field["options"])`, a workspace
  `StochSimulWs(context, options.order)` and calls `stoch_simul_core!`.
- `StochSimulOptions` (`src/perturbations.jl:1-45`) has 9 fields and reads exactly these JSON keys
  (lines 24-41): `noprint` (any value sets `display=false`), `dr_cycle_reduction` (only if `true`: `dr_algo="CR"`),
  `first_period`, `irf`, `nar`, `nonstationary`, `order`, `periods`. Defaults (lines 14-23): `display=true`,
  `dr_algo="GS"`, `irf=40`, `nar=5`, `order=1`, `periods=0`.
- **Unknown keys are silently ignored** (confirmed: the `for (k, v)` loop at lines 24-42 has no `else` branch and
  nothing is logged), as the lead was told. Consequences, checked against the JSON that the 7.2 preprocessor emits
  (`preprocessor_options.txt`, produced by `preprocessor_options.sh`):
  - **`ar` is silently ignored**: the preprocessor's key is `ar` (MATLAB option `ar`, default 5), the code reads
    `nar` (a Dynare.jl-only name, no preprocessor key `nar` exists). So `ar=8` has no effect; 5 is always used.
  - `first_period` and `nonstationary` are read but are not `stoch_simul` options of Dynare 7.2 (no JSON key
    comes from the `.mod` file; they exist only for the Julia keyword interface of `localapproximation!`).
  - Silently ignored (JSON keys): `drop`, `hp_filter`, `one_sided_hp_filter`, `bandpass.indicator`,
    `bandpass.passband`, `filtered_theoretical_moments_grid`, `irf_shocks`, `relative_irf`,
    `impulse_responses.plot_threshold`, `nocorr`, `nodecomposition`, `nofunctions`, `nomoments`,
    `nomodelsummary`, `nograph`, `nodisplay`, `graph_format`, `replic`, `simul_replic`, `qz_criterium`,
    `qz_zero_threshold`, `solve_algo`, `aim_solver` (so `dr=aim` runs the default solver), `k_order_solver`,
    `conditional_variance_decomposition`, `pruning`, `partial_information`, `dr_logarithmic_reduction`
    (so `dr=logarithmic_reduction` runs the default solver), `dr_cycle_reduction_tol`,
    `dr_cycle_reduction_maxiter`, `dr_logarithmic_reduction_tol`, `dr_logarithmic_reduction_maxiter`, `loglinear`,
    `TeX`, `dr_display_tol`, `contemporaneous_correlation`, `SpectralDensity.trigger`.
    (`graph`/`print` arrive as `nograph=false`/`noprint=false`; `noprint=false` still sets `display=false`
    because the code tests only the presence of the key, line 26: **`stoch_simul(print)` switches the display
    off**.)
  - This breaks CLAUDE.md §8 (unsupported options of a supported command must raise a clear error).
- **Default order.** The 7.2 preprocessor puts `order: 2` in the JSON of every `stoch_simul` statement, also
  when the `.mod` file gives no order (MATLAB's default is 2, manual and `default_option_values.m:358`), so
  `stoch_simul;` and `stoch_simul(irf=0);` reach Dynare.jl as order 2. The code default `order = 1` (line 21) is
  then only used for `StochSimulOptions(Dict())`, which other code calls to get a first-order solution
  (`src/newton_solver.jl:99`, `src/occbin/*.jl`, `src/estimation/*.jl`, `src/perfectforesight/*.jl`).
  *Unclear:* whether the 7.0 preprocessor of `DynarePreprocessor_jll` (pinned `~7.0.0`) also writes `order: 2` by
  default (the jll binary could not be run outside Julia on this machine: dyld error); PORTING_STATUS.md says
  "README: only order=1".

## 2. What is computed, by order

`stoch_simul_core!` (`src/perturbations.jl:457-521`) calls `compute_stoch_simul!` (lines 534-636), then shows
results, computes first-order IRFs and simulates.

| item | order 1 | order 2 | order 3 |
|---|---|---|---|
| steady state | `compute_steady_state!` (line 547), in `results.trends.endogenous_steady_state` | same | same |
| first-order decision rule | `compute_first_order_solution!` (lines 638-668): generalized Schur or cycle reduction; stored in `results.linearrationalexpectations` (`g1` = n x (n_states + n_exo + 1), `g1_1`, `g1_2`, `eigenvalues`, `stationary_variables`, `endogenous_variance`) | same | same (the `order == 2` test at line 563 is false: **nothing else is computed and no error or warning is raised**; `KOrderWs` is only built inside the order-2 block) |
| higher-order terms | - | lines 563-612: Jacobian and Hessian of the dynamic model (`get_dynamic_derivatives2!`), `KOrderPerturbations.k_order_solution!` with `moments = [0, vec(Sigma_e)]`; the result `G = [g1, G2]` is copied to `results.solution_derivatives` (line 612). `G2` is n x (n_states + n_exo + 1)^2 (unfolded; the last index is the perturbation parameter sigma), rows in Dynare.jl's endogenous order, columns in `i_bkwrd_b` order (*unclear* how that order relates to MATLAB's decision-rule order: map by names). The code prints `order` with `@show order` (line 564, a debugging leftover). | - (`dynamic_derivatives3!` exists in `src/dynare_functions.jl:117,189` but `perturbations.jl` never calls it; *unclear* whether `k_order_solution!` of the installed KOrderPerturbations handles order 3, `KOrderSolver.jl:590` indexes `moments[m]` while `:723` passes only `moments[2]` to `make_gsk!`, and `perturbations.jl:606` supplies just `[0, vec(Sigma_e)]`: third moments are not given) |
| theoretical moments | variance of all endogenous variables (`compute_variance!`, line 667, `LRE_results.endogenous_variance`); the *mean* shown is the steady state (line 56); no `oo_.mean`, no skewness | none (the order-1 variance is computed but nothing of order 2: no mean correction, no pruned moments) | none |
| variance decomposition | computed inside `display_variance_decomposition` (line 242) from the LRE package, **only for the display, not stored**; MATLAB stores `oo_.variance_decomposition` | none | none |
| autocorrelation, correlation | computed inside the display functions (lines 286, 335), not stored; `nar` lags (see above: `ar` is ignored) | none | none |
| conditional variance decomposition, spectral density, HP/bandpass-filtered moments, `contemporaneous_correlation` | not implemented (options ignored) | - | - |
| IRFs | `irfs!` (lines 671-705), only if `order == 1 && irf > 0` (line 473) | **none** | none |
| simulation (`periods > 0`) | lines 489-519, first order only (`simul_first_order!`, `src/simulations.jl:35-100`) | **first-order simulation, whatever the order** (no `pruning`, no second-order terms) | same |

### 2.1 Displays

- Order 1 (`display_stoch_simul`, lines 47-70): coefficients of the solution function, `THEORETICAL MOMENTS`
  (mean = steady state, std, variance), variance decomposition, correlation matrix, autocorrelation. Only
  stationary variables are shown (like MATLAB).
- Order 2 (`display_stoch_simul2`, lines 72-80, 115-193): only the table of the order-2 coefficients
  ("Δσ", linear terms, products of states, state x shock, shock x shock) built from `results.solution_derivatives`;
  no moments, no variance decomposition.
- Order 3: nothing is displayed.
- `nofunctions`, `nomoments`, `nodecomposition`, `nocorr` do nothing (ignored); only `noprint` switches the
  whole display off.

### 2.2 IRFs (`irfs!`, lines 671-705)

- Stored in `results.irfs[exogenous_name]` (a `Dict{Symbol, AxisArrayTable}`): one table per shock, `periods` rows
  (the period of the shock is period 1), one column per original endogenous variable (names: long names, or
  names when the long names are not unique, lines 677-682). MATLAB stores `oo_.irfs.<var>_<shock>` series.
- **The shock is not MATLAB's.** MATLAB's `stoch_simul` uses column `i` of the lower Cholesky factor of
  `Sigma_e` (`cs(:,i)`), i.e. a one-standard-deviation *orthogonalised* shock that also moves the correlated
  shocks that come before it in the ordering. `irfs!` computes `C = cholesky(model.Sigma_e + 1e-14*I)` (line 683) but never uses it:
  line 691 sets only `x[i] = robustsqrt(Sigma_e[i,i])`, i.e. a shock to variable `i` alone with its own standard
  deviation. For uncorrelated shocks the two agree up to `robustsqrt(x) = sqrt(x + eps())` (line 195: a relative
  error of about `eps/sigma^2`, ~1e-12 for sigma = 0.009); for correlated shocks (example1 and example2 of this
  folder have correlation 0.1) they differ. `irf_shocks` and `relative_irf` do not exist.
- The simulation of the response is the first-order recursion `y_t = A y_{t-1}` after `y_1 = B x` (lines 692-697).
- Plots are made for every IRF run (`plot_irfs`, lines 482-486, in `<modfilepath>/graphs/`), also with `nograph`
  (ignored).

### 2.3 Simulation (`periods > 0`, lines 489-519)

- Starts at the steady state (or at `histval` if present; with a linear trend it starts at
  `steadystate - linear_trend`), shocks `randn(periods, n_exo) * C.U` with `C = cholesky(Sigma_e)` (lines 507-508),
  global RNG, no seed control, and a first row of zeros: `x = vcat(zeros(1, n_exo), randn(...))`. The shock
  construction therefore equals MATLAB's `randn(nxs,T)'*chol(Sigma_e)` in distribution, but a singular
  `Sigma_e` makes `cholesky` fail (MATLAB drops zero-variance shocks, `simult.m`: `i_exo_var`).
- The result is `Simulation(first_period, first_period + periods - 1, "", "stoch_simul", table)` appended to
  `results.simulations`; the table has `periods + 1` rows (the first row is the initial value; MATLAB's
  `oo_.endo_simul` has no initial column) and all endogenous variables including auxiliary ones.
- No `drop`, no simulated moments (mean, std, skewness, kurtosis, correlations, autocorrelations, variance
  decomposition), no filters, no `oo_.exo_simul`: the shocks that were drawn are not stored (the matrix `x` is
  local), so a run cannot be replayed with the same shocks.
- The simulation uses `A` and `B` from `make_A_B!` (lines 373-382) = the first-order solution, at any order.

## 3. Other things found on the way

- `localapproximation!` (lines 427-442) builds `StochSimulWs(context, order=options.order)` with a keyword, but the
  constructor `StochSimulWs(context, order)` (line 388) takes a positional argument: *unclear*, probably a
  `MethodError` (not run).
- `check!` (line 523) is a stub (`Nothing`): `check;` does nothing and `stoch_simul` raises no error for models
  that violate the Blanchard-Kahn conditions beyond what the LRE package does (not examined).
- `model.Sigma_e` is used as is: `shocks` blocks with covariances, `varexo` with zero variance and `M_.Skew_e`
  (skew normal shocks, new in Dynare 7.0) have no counterpart in the reading above (*unclear* for the first two:
  they are handled where `shocks!` fills `Sigma_e`, not examined here; skew shocks are not handled).
- `loglinear`, `partial_information`, `discretionary_policy` are ignored silently (see 1).

## 4. What is missing against the fixtures of this folder (by fixture file)

| fixture | MATLAB result | Dynare.jl today |
|---|---|---|
| `fixtures_<m>_model.csv` (steady state, parameters, orders) | `oo_.dr.ys`, `M_` | steady state available (`results.trends`); DR-order and `order_var` have no counterpart (names must be mapped) |
| `fixtures_<m>_dr.csv`, order 1 (`ghx`, `ghu`) | `oo_.dr.ghx/ghu` | `g1_1`, `g1_2` of the LRE results: comparable after a permutation by names |
| `fixtures_<m>_dr.csv`, order 2 (`ghxx`, `ghxu`, `ghuu`, `ghs2`, `g_0..g_2`) | k-order / second-order solver | `results.solution_derivatives[2]`: available (unfolded, with sigma); comparison needs the layout mapping of `README.md` |
| order 3 (`ghxxx..ghuss`, `g_3`) | k-order solver | **missing** (not computed, no error) |
| `fixtures_<m>_moments.csv` theoretical, order 1 | `oo_.mean`, `var`, `autocorr`, `contemporaneous_correlation` | variance stored; autocorrelation, correlation only displayed; mean not stored |
| same, order 2 (no pruning: order-1 variance + mean correction; pruning: pruned state space) | | **missing** |
| same, order 3 with `pruning` | `pruned_SS.pruned_state_space_system` | **missing** |
| `fixtures_<m>_decomp.csv` (unconditional and conditional variance decomposition) | | order 1 unconditional only displayed; the rest missing |
| `fixtures_<m>_simult.csv` + `shocks_<m>.csv` (paths from given shocks, order 1, 2, 2p, 3, 3p) | `simult_` | no `simult_` equivalent (first order recursion exists in `simulations.jl`); orders 2, 3 and pruning missing |
| `fixtures_<m>_stoch_simul_paths.csv` (`oo_.exo_simul`, `oo_.endo_simul`) | | shocks are not stored, no drop; only order 1 |
| simulated moments (`b2_*`, `d_b2_*`) | `disp_moments` | missing |
| `fixtures_<m>_irf.csv`, order 1 | `oo_.irfs` | exists but with a different shock for correlated shocks (see 2.2), different storage |
| IRFs at order >= 2 (`irf_draws`, `irf_e1`, `irf_stat`) | `irf.m` | missing |
| options (`d_*`) | | `ar`, `hp_filter`, `one_sided_hp_filter`, `bandpass_filter`, `conditional_variance_decomposition`, `contemporaneous_correlation`, `k_order_solver`, `dr=logarithmic_reduction`/`aim`, `spectral_density`, `irf_shocks`, `relative_irf`, `pruning`, `replic`, `drop`, `periods` (partly) are silently ignored |
