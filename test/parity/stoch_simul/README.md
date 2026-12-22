# Parity fixtures for `stoch_simul` at order 1, 2 and 3 (MATLAB Dynare 7.2)

Reference values written by MATLAB Dynare **7.2** (`stoch_simul` at orders 1, 2 and 3, with and without
pruning): steady state, every decision-rule array of `oo_.dr`, theoretical and simulated moments,
variance decompositions, simulations from given shocks, and IRFs (exactly reproducible at order >= 2 through
recorded random draws). Nothing in this folder was typed by hand: every number comes from `make_fixtures.m`
run by MATLAB. What Dynare.jl does today for the same statement is in `dynare_jl_today.md`.

* Machine: Apple M4 Mac mini (arm64), macOS, MATLAB R2026a (26.1.0.3276743, Update 3), Dynare 7.2
  (`/Applications/Dynare/7.2-arm64`), 2026-12-20. The machine is in line 2 of every CSV header.
  MATLAB on x86_64 can differ in the last bits (CLAUDE.md section 6): regenerate on one platform only.
* Tolerance to use (suggestion, to be confirmed by the first Julia comparison): steady state and decision
  rules `1e-8` relative (the deterministic results agree between MATLAB solvers at 3e-14, see `checks_*.txt`);
  theoretical moments `1e-8`; paths from given shocks `1e-9`. Statistical comparisons: see "IRFs" below.
* MATLAB time: about 3 minutes of MATLAB (42 + 40 + 40 + 5 cases; the three full runs took 40 s, 30 s and 40 s of
  script time each, plus about 30 s of start-up). MATLAB R2026a often crashes at exit after the script has
  finished ("fatal error", exit status 137): the fixtures are complete (`run_matlab.sh` tests for the last line
  `make_fixtures: done`).

## Models

| model | what | why |
|---|---|---|
| `example1/` | Dynare test suite `example1` (6 endogenous, 2 shocks, `steady_state_model`; `test/models/example1/example1.mod`) | the standard small model; `test/models/example1` is the same model. The installed Dynare 7.2 has no `examples/example1.mod` (`<REF>/examples` holds only subfolders such as `stochastic_simulations`), so there is nothing to diff against |
| `example2/` | the same with `c(+2)` in the Euler equation (`0.5*(c(+1)+c(+2))`): one auxiliary variable, `maximum_lead = 2` internally | leads beyond one period: tests auxiliary-variable handling (the auxiliary variable is last in declaration order and is left out of `var_list`/moments) |
| `caldara2012/` | `test/models/DSGE_mod/Caldara_et_al_2012`: 12 endogenous, 2 shocks (level and volatility), recursive preferences. The original runs `stoch_simul(order=2,...)` and `order=3` | the published DSGE_mod model with order 2 and 3 and stochastic volatility; the third-order terms matter. Its `steady_state_model` also changes the parameter `nu` (recorded in `fixtures_caldara2012_model.csv`): a Dynare.jl issue to watch |
| `rbc_loglinear/` | a four-variable RBC written for this folder | the three models above have zero steady-state values (`a`, `b`, ...), so `loglinear` cannot be tested on them; `rbc_loglinear` has strictly positive steady states. Used for the `loglinear` cases only (order 1) |

**Added 2026-12-21 (same machine and versions; the fixtures of the four models above were not regenerated):**

| model | what | why |
|---|---|---|
| `fs2000/` | fs2000 at the calibration of `../forecast/fs2000_common.inc` (= `../fs2000_likelihood/fs2000_rho005.mod`), without `steady`, `estimated_params`, `varobs`: 15 endogenous (one auxiliary for `c(+2)`, `P(+2)`), 2 shocks | static, purely forward and "both" variables, and a state (`y(-1)`) that only a static equation uses. Its second-order rule exposed a bug: the generalized Sylvester solver lost all accuracy on a 2x2 Schur block with a tiny subdiagonal element (QuasiTriangular, fixed in the user's fork; see `PORTING_STATUS.md`) |
| `sw2007/` | Smets and Wouters (2007), `../sw2007/sw2007_common.inc` up to the `shocks` block | the medium-scale model of the port. It is `model(linear)`: at `order=2` MATLAB solves at order 1 (zero Hessian; `oo_.dr` has `ghx`, `ghu` only), and `order=3` and `k_order_solver` fail in MATLAB 7.2 (`k_order_pert was unable to compute the solution`: the file has three parameters that are never set, `ccs`, `cinvs`, `crdpi`, NaN, which the k-order MEX refuses). The test compares what MATLAB computes and skips the failed cases (`sw2007/cases.csv`) |

These two models have the cases `a_o1`, `a_o2`, `a_o3` (options `periods=0, irf=0, nograph, nomoments`) and
`d_o2_kord` only (`ss_cases.m`), and are used by stage 1 of `test_stoch_simul.jl` (decision rules) only.
`make_fixtures.m` also wrote the other fixture files for them (`shocks_`, `fixtures_*_simult.csv`, ...: some
are empty or partial because the other cases don't exist, and `checks_sw2007.txt` records the `simult_`
FAILs of the order-1 fallback); nothing reads them yet. Regenerate with `./run_matlab.sh fs2000` and
`./run_matlab.sh sw2007` (about 30 s each).

**Added 2026-12-21 (zero-Hessian fallback, `PYDYNARE_TRIAGE.md` #960; same machine and versions; the other
fixtures were not regenerated):**

| model | what | why |
|---|---|---|
| `cubic/` | `y = rho*y(-1) + a*y(-1)^3 + e`, `c = 0.3*y + b*c(+1)` (written for this folder), steady state 0 | the second derivatives are zero at the steady state but not structurally (`6*y(-1)`): `M_.hessian_eq_zero` is false and MATLAB solves at orders 2 and 3 (`ghxxx` = 6 for `y`). Dynare.jl tested the Hessian's values at the steady state and went back to order 1 |
| `linear/` | two linear equations written with `model;` (not `model(linear)`), non-zero steady state | structurally zero Hessian: `M_.hessian_eq_zero` is true and MATLAB solves at order 1 at orders 2 and 3 (with `k_order_solver` at order 3: `g_0`, `g_1` as well) |

Same four cases as fs2000 and sw2007 (stage 1 only). `M_.hessian_eq_zero` is `isempty(M_.nonzero_hessian_eqs)`,
written by the preprocessor (the equations with a symbolically nonzero second derivative; the field is not
written when no command needs order 2). Dynare.jl reads the same information from the sparsity pattern of
the second derivatives in the JSON (`dynamic_g2_sparse_indices`, empty for `linear` and `sw2007`, not for
`cubic`). Regenerate with `./run_matlab.sh cubic` and `./run_matlab.sh linear`.

`fallback/` (run by `./run_fallback_matlab.sh`, script `make_fallback_fixtures.m`, about 30 s; `linear/common.inc`
is the `common.inc` of these runs, `sw2007/common.inc` their `sw2007_ss.inc`; regenerated 2026-12-22 with the
row `sw2007_o2_forecast` added, the other rows unchanged): what follows the fallback. `fixtures_fallback.csv`: per run the status,
`M_.hessian_eq_zero`, `options_.order` after the run, the fields of `oo_.dr`, the error identifier and message;
`fixtures_fallback_irf.csv`: `oo_.irfs` of `linear_o2_sim`.

| run | what | MATLAB |
|---|---|---|
| `linear_o1_forecast` | `stoch_simul(order=1)`, `forecast(periods=5)` | works |
| `linear_o2_forecast` | `stoch_simul(order=2)` (fallback), `forecast(periods=5)` | stoch_simul works at order 1, restores `options_.order = 2` (`stoch_simul.m:446`); `forecast` (`+forecasts/stochastic_classical.m:58`, `simult_` at `options_.order`) stops: "Unrecognized field name 'ghs2'." |
| `linear_o3_forecast` | the same at order 3 | "g_2 is not allocated in dr" |
| `linear_o2_sim` | `stoch_simul(order=2, periods=200, drop=50, irf=8)` | works: the simulation and the IRFs run inside stoch_simul, at order 1 (deterministic IRFs, in the fixture) |
| `cubic_backward_o2` | `cubic` without `c` (purely backward) at order 2 | "2nd and 3rd order approximation not implemented for purely backward models" (`stochastic_solvers.m:232-237`): the Hessian is not structurally zero, and MATLAB solves purely backward models at order 1 only |
| `linear_backward_o2` | a purely backward linear model at order 2 | works: the fallback comes first |
| `sw2007_o2_forecast` | Smets and Wouters (2007) (`model(linear)`, `sw2007/common.inc` copied as `sw2007_ss.inc`) at order 2, then `forecast(periods=5)` | as `linear_o2_forecast`: "Unrecognized field name 'ghs2'." |

Dynare.jl now follows: the fallback is decided by the sparsity pattern, a purely backward model with a
non-zero Hessian at order 2 or 3 stops with MATLAB's message, and `forecast` after the fallback stops with
its own message (MATLAB's is an accident of `simult_`: the forecast would need the decision rule of the
order of the command). `results.stoch_simul.options_order` keeps the order of the command (MATLAB's
`options_.order` after `stoch_simul`).

Each model folder has `common.inc` (the model; `@#include`d by every case) and one `<case>.mod` per case:
`@#include "common.inc"` plus one `stoch_simul(...)` line (`cases.csv` lists the options and the run status).
No inline MATLAB (`verbatim`), no `check`, `steady` or plotting. Dynare.jl can run every `.mod`
unchanged (the `@#include` is handled by the preprocessor).
Edits to the originals: `example1`/`example2`: removed `verbatim`, `check`, the `stoch_simul` line and an undeclared `phi = 0.1;`;
**the covariance of `e` and `u` is changed to a correlation of 0.1** (the original `var e, u = 0.009*0.009`, which with
`stderr 0.009` makes `Sigma_e` singular and `simult` fails at `chol`). The correlation also makes Cholesky-based
IRFs differ from the diagonal ones (see "Surprises"). `caldara2012`: `extreme_calibration` macro fixed at 0 and
everything that is not the model removed. Only `<model>/*.mod`, `cases.csv` and `common.inc` are in the model folders.

## Files

For each model `<m>` in {`example1`, `example2`, `caldara2012`, `rbc_loglinear`}:

| file | content |
|---|---|
| `<m>/common.inc`, `<m>/<case>.mod`, `<m>/cases.csv` | models and cases (see above). `cases.csv`: case, kind (a, b, c, d), order, pruning, status, seconds, options |
| `fixtures_<m>_model.csv` | quantity, name, name2, index, value: `endo_is_auxiliary`, `exo`, `order_var` (declaration index of each row of the decision rule), `state_var` (the state variables in decision-rule order), `param` (after the steady-state computation), `stderr`, `Sigma_e`, `steady_state` (`oo_.dr.ys`), `count` (`nstatic`, `npred`, `nspred`, ...), first-order eigenvalues |
| `fixtures_<m>_dr.csv` | all arrays of `oo_.dr` as MATLAB stores them, one row per row of the array, columns `c1..cK`: `ghx ghu ghxx ghxu ghuu ghs2 ghxxx ghxxu ghxuu ghuuu ghxss ghuss g_0 g_1 g_2 g_3`. Cases `o1` (= `a_o1`), `o2`, `o3`, and `o2k` (= `d_o2_kord`: `k_order_solver` at order 2). Rows are in decision-rule order (`order_var`) |
| `fixtures_<m>_dr_labels.csv` | what each column of each array is (e.g. `ghxx` column 5 = `S2*S2` = `k(-1)*...`, `g_2` columns are the folded tuples) |
| `fixtures_<m>_moments.csv` | wide: case, quantity, index, name, one column per variable. Quantities `mean`, `var` (n rows: the covariance matrix `oo_.var`), `autocorr` (index = lag, n rows per lag), `contemporaneous_correlation`, `skewness`, `kurtosis` (excess), `mean_correction` (`oo_.gamma_y{ar+3}`, order 2 without pruning) |
| `fixtures_<m>_decomp.csv` | `variance_decomposition` (percent) and `conditional_variance_decomposition` (index = horizon; shares summing to one) |
| `shocks_<m>.csv` | 60 periods of shocks (`RandStream('mt19937ar','Seed',20261221)`, after the Cholesky factor) for `simult_` |
| `fixtures_<m>_simult.csv` | paths of `simult_` fed with `shocks_<m>.csv` at order 1, 2, 2 with pruning, 3, 3 with pruning; each from the steady state (`simult_<tag>`, period 0 = `dr.ys`) and from `ys + 0.01*cos(1:n)'` (`_y0`) |
| `fixtures_<m>_stoch_simul_paths.csv` | `oo_.exo_simul` and `oo_.endo_simul` of the cases `b2_*` (`stoch_simul(periods=100, drop=30)`): the shocks `stoch_simul` drew and the resulting paths |
| `fixtures_<m>_irf.csv` | `oo_.irfs` of the `c_*` cases (rows: case, shock, period; columns: variables) |
| `fixtures_<m>_irf_draws.csv` | the random shocks that `irf.m` used in the `c_o2 ... c_o3p_rel` cases (`replic=20`, `drop=20`): one row per shock-IRF, replication, period |
| `fixtures_<m>_irf_e1.csv` | the shock vector `e1` and the arguments of `irf.m` (`long`, `drop`, `replic`, `iorder`) for each case and shock |
| `fixtures_<m>_irf_stat.csv` | IRFs with many replications for statistical comparison: `c_stat_*` (`replic=1000`) and `c_default_*` (`replic=50`, the default): `mean` and `se` (Monte Carlo standard error of each point) |
| `fixtures_<m>_spectral_density.csv` | `oo_.SpectralDensity` of `d_o1_sd` (`spectral_density`, grid 64) |
| `fixtures_<m>_fields.csv` | which fields `oo_`/`oo_.dr` hold after each case (e.g. no `oo_.mean` at order 3 without pruning) |
| `printed_<m>.txt` | the MATLAB command-window output of `a_o1`, `a_o2`, `a_o2p` (display format reference) |
| `checks_<m>.txt` | internal consistency checks (PASS/FAIL/INFO), see below |

Common files: `make_fixtures.m` (the driver, the only writer of fixtures), `ss_cases.m` (the cases),
`ss_instrument.m` (the instrumented `irf.m`), `run_matlab.sh` (waits until no other MATLAB runs, copies the scripts
and one `common.inc` to a temporary folder, runs MATLAB there, never inside `/Applications/Dynare`),
`preprocessor_options.sh` and `preprocessor_options.txt` (the JSON the 7.2 preprocessor produces for each
`stoch_simul` option), `dynare_jl_today.md`, `.gitignore` (`!*.m`).

**Regenerate** (about 1 minute per model):
`./run_matlab.sh example1` (likewise `example2`, `caldara2012`, `rbc_loglinear`), with `OUT_DIR=<folder>` to write
elsewhere (default: this folder) and `ONLY=a_o1,c_o2` to run a few cases. The DynareJulia jll preprocessor
(7.0) could not be run outside Julia on this machine (dyld symbol error), so I could not diff its JSON against
the 7.2 one: `preprocessor_options.txt` is 7.2 only.

**Format**: two `#` header lines (second: Dynare version, MATLAB version, machine, date); values written with
`%.17g`; `NaN` where MATLAB returns NaN; empty fields pad shorter rows. The files with the model name inside are
read with a CSV reader that skips lines starting with `#`.

## Cases

All cases of a model use the same options at every order (so that a Julia loop over cases is regular). Option
`nograph` is always given and `noclearall` is used.

* **A, `a_o1 a_o2 a_o2p a_o3 a_o3p`**: `stoch_simul(order=k[, pruning], periods=0, irf=0, nograph, contemporaneous_correlation[, conditional_variance_decomposition=[1 4 20]])`.
  Decision rules: all arrays above, in `fixtures_<m>_dr.csv` (cases o1, o2, o3, o2k only: the pruned cases give
  the same arrays, which the checks verify to `1e-14`). Moments, what MATLAB computes (from the source, matches the fixtures):
  * order 1: `disp_th_moments` (`th_autocovariances`): mean = steady state; variance, autocorrelation, correlation, variance decomposition;
  * order 2 without pruning: the same first-order variance and autocorrelation, **plus a mean correction**: `oo_.mean = ys + oo_.gamma_y{ar+3}` (`mean_correction` row);
  * order 2 or 3 with pruning: `disp_th_moments_pruned_state_space` (`+pruned_SS/pruned_state_space_system`): mean, variance, correlation, autocorrelation of the *pruned* system, including second-order terms; variance decomposition and conditional variance decomposition only at order 2 (computed from the first-order terms);
  * order 3 without pruning: **no theoretical moments are stored** (see `fixtures_<m>_fields.csv`; `th_autocovariances` does not support order 3);
  * HP and bandpass filters are supported only at order 1 (theoretical), also in simulations (all orders).
* **B, `b2_*`**: `stoch_simul(order=k[, pruning], periods=100, drop=30, ...)` at each order, with and without pruning. `fixtures_<m>_stoch_simul_paths.csv`
  holds `oo_.exo_simul` (100 x nexo) and `oo_.endo_simul` (n x 100, the initial column is dropped by `simult`; all endogenous
  variables incl. auxiliary, declaration order). The shocks are `transpose(randn(nxs,periods))*chol(Sigma_e)` from the default stream
  (MATLAB's `mt19937ar`, seed 0, reset at every `dynare` run; verified: exo_simul equals this to 0, and the five orders drew the same shocks). The simulated moments (mean, variance, skewness,
  excess kurtosis, autocorrelation, correlation, simulated variance decomposition: one shock at a time, rows do not sum to 100 with correlated shocks or at order >= 2) drop the first
  `drop` = 30 periods. `simult_` with a seeded shock file (`shocks_<m>.csv`): `fixtures_<m>_simult.csv`, from the steady state and from a perturbed initial state.
  `checks` verify that `simult_(exo_simul)` reproduces `endo_simul` to 0.
* **C, IRFs**:
  * order 1 (`c_o1`, `c_o1_rel` = `relative_irf`, `c_o1_shocks` = `irf_shocks=(e)`): deterministic. Shock = column *i* of the lower Cholesky factor of `Sigma_e` (`get_lower_cholesky_covariance`): for correlated shocks it also moves the shocks that come later. `relative_irf` multiplies by `100/cs(i,i)`. Only shocks with `cs(i,i) > 5e-7` are used.
  * order >= 2 (`irf.m`): `replic` replications; each draws `ex1 = randn(long+drop, nxs)*chol_S`; two paths start from the *deterministic steady state* (`dr.ys`): one with the shock vector `e1` added in period `drop+1`, one without; `oo_.irfs` = mean over replications of the difference, in periods `drop+1..drop+long`. `relative_irf` at order >= 2 uses the shock `cs(:,i)/cs(i,i)/100` and applies no other scaling. `c_o2, c_o2p, c_o3, c_o3p, c_o2_rel, c_o2_shocks, c_o3p_rel` (`irf=20, replic=20, drop=20`) record the draws (`fixtures_<m>_irf_draws.csv`, shocks after `chol`) and `e1`, so `oo_.irfs` can be reproduced to `1e-15` by Julia replaying the draws through a Julia `simult_` (the check does this in MATLAB: max abs diff 0). The draws of each shock are the same in every case (the seed is reset), so only `c_o2` is stored in full.
  * statistical references: `c_stat_o2, c_stat_o2p, c_stat_o3, c_stat_o3p` (`replic=1000`, default `drop=100`, `irf=30`) and `c_default_o2p, c_default_o3p` (default `replic=50`); the file has the mean and the Monte Carlo standard error. Compare Julia with its own random draws by requiring `|mean_julia - mean_matlab| <= 4*sqrt(se_matlab^2 + se_julia^2)` (a test statistic of this kind with at least 1000 replications; state the sample size in the test).
  * IRFs without pruning at order >= 2 can explode (NaN, warning); not the case for these models at the sizes used here (`grep NaN` finds none).
* **D, options**: see the table below. Cases `d_*`: `ar=8`, `hp_filter=1600`, `bandpass_filter` (theoretical, order 1), `hp_filter`, `one_sided_hp_filter`, `bandpass_filter` with `periods=100` (simulation, order 1), `hp_filter` with `pruning` at order 2, `dr=cycle_reduction`, `dr=logarithmic_reduction`, `dr=aim`, `k_order_solver` at order 2, `spectral_density`, `nomoments`, `nodecomposition`+`nocorr`.
  The `d_*` cases that only change the solver or what is printed give the numbers of `a_o1` (the checks verify the decision rule: `<=3e-14`) and their moments are not repeated in `fixtures_<m>_moments.csv`.
  Filtered moments replace the moments (`oo_.var` etc. are those of the filtered series). `d_b2_o2p_hp` is the filter on a pruned order-2 simulation (the theoretical filtered moments exist at order 1 only).
  `rbc_loglinear`: `a_o1_loglinear`, `b2_o1_loglinear`, `c_o1_loglinear`: with `loglinear` MATLAB reports `oo_.dr.ys` and `oo_.mean` as the **log** of the steady state and all IRFs/moments for log deviations (the check "dr vs a_o1" is INFO because of that).
* **E, `checks_<m>.txt`**: see below.

## Option table (every `stoch_simul` option of 7.2, with the default and the coverage)

JSON key = what the 7.2 preprocessor emits (see `preprocessor_options.txt`; note `order: 2` is **always** present).
"Fixture" = a case in this folder that changes numbers because of the option; "-" = no numerical effect covered.

| option | default | JSON key | fixture |
|---|---|---|---|
| `order = INTEGER` | 2 | `order` | orders 1, 2, 3 (cases a, b, c) |
| `pruning` | off | `pruning` | `*_o2p`, `*_o3p`, `d_b2_o2p_hp` |
| `k_order_solver` | off; **the preprocessor sets it for `order >= 3`** | `k_order_solver` | `d_o2_kord`; at order 3 the generated MATLAB driver contains `options_.k_order_solver = true`, but the JSON of `order=3` has no `k_order_solver` key (`preprocessor_options.txt`): Dynare.jl must imply it itself |
| `periods = INTEGER` | 0 (theoretical moments) | `periods` | `b2_*` (100) |
| `drop = INTEGER` | 100 | `drop` | 30 in `b2_*`; `c_stat_*` default |
| `replic = INTEGER` | 50 (1 at order 1) | `replic` | `c_o2..` (20), `c_stat_*` (1000), `c_default_*` (50) |
| `simul_replic = INTEGER` | 1 | `simul_replic` | not covered (needs `periods`; changes the moments only) |
| `irf = INTEGER` | 40 | `irf` | `c_*`; 0 in the others |
| `irf_shocks = ( VARIABLE_NAME ... )` | all | `irf_shocks.symbol_list` | `c_o1_shocks`, `c_o2_shocks` |
| `relative_irf` | off | `relative_irf` | `c_o1_rel`, `c_o2_rel`, `c_o3p_rel` |
| `irf_plot_threshold = DOUBLE` | 1e-10 | `impulse_responses.plot_threshold` | - (graph only) |
| `ar = INTEGER` | 5 | `ar` | `d_o1_ar8` (8; autocorr 1..5 equal `a_o1`) |
| `hp_filter = DOUBLE` | 0 (off) | `hp_filter` | `d_o1_hp`, `d_b2_o1_hp`, `d_b2_o2p_hp` |
| `one_sided_hp_filter = DOUBLE` | 0 | `one_sided_hp_filter` | `d_b2_o1_ohp` (simulation only; not available for theoretical moments) |
| `bandpass_filter [= [HIGH LOW]]` | off; band `[6 32]` | `bandpass.indicator`, `bandpass.passband` | `d_o1_bp`, `d_b2_o1_bp` (default band only) |
| `filtered_theoretical_moments_grid = INTEGER` | 512 | `filtered_theoretical_moments_grid` | `d_o1_sd` (64) |
| `spectral_density` | off | `SpectralDensity.trigger` | `d_o1_sd` |
| `contemporaneous_correlation` | off | `contemporaneous_correlation` | `a_*`, `b2_*` |
| `conditional_variance_decomposition = INTEGER or [INTEGER1 INTEGER2 ...]` | none | `conditional_variance_decomposition` | `a_o1`, `a_o2`, `a_o2p` ([1 4 20]) |
| `nodecomposition` | off | `nodecomposition` | `d_o1_nodecomp_nocorr` (output only) |
| `nocorr` | off | `nocorr` | `d_o1_nodecomp_nocorr` |
| `nomoments` | off | `nomoments` | `d_o1_nomoments` |
| `nofunctions` | off | `nofunctions` | the `c_*` cases (output only) |
| `nomodelsummary` | off | `nomodelsummary` | - (output only) |
| `noprint` / `print` | print | `noprint` | - (output only; `print` gives `noprint: false`) |
| `nograph` / `graph` | graph | `nograph` | all cases use `nograph` |
| `nodisplay` | off | `nodisplay` | - |
| `graph_format = FORMAT` | `eps` | `graph_format.symbol_list` | - |
| `tex` | off | `TeX` | - |
| `dr = default / cycle_reduction / logarithmic_reduction / aim` | `default` (generalized Schur) | `dr_cycle_reduction`, `dr_logarithmic_reduction`, `aim_solver` | `d_o1_cr`, `d_o1_lr`, `d_o1_aim` (same decision rule to 3e-14) |
| `dr_cycle_reduction_tol`, `dr_cycle_reduction_maxiter`, `dr_logarithmic_reduction_tol`, `dr_logarithmic_reduction_maxiter` | 1e-7, 100, 1e-12, 100 | same names | `cr_o1_tol12`, `cr_tol16`, `cr_maxit1` to `cr_maxit9` (section "Cycle reduction"; no effect on the numbers at convergence) |
| `qz_criterium = DOUBLE` | `1+1e-6` | `qz_criterium` | not covered (affects the unit-root classification only) |
| `qz_zero_threshold = DOUBLE` | 1e-6 | `qz_zero_threshold` | not covered |
| `solve_algo = INTEGER` | 4 | `solve_algo` | not covered (steady-state solver) |
| `dr_display_tol = DOUBLE` | 1e-6 | `dr_display_tol` | - (display only) |
| `loglinear` | off | `loglinear` | `rbc_loglinear` (`a_o1_loglinear`, `b2_o1_loglinear`, `c_o1_loglinear`) |
| `partial_information` | off | `partial_information` | not covered (needs a model with unobserved states) |
| `symbol_list` (variables after the options) | all endogenous | not in `options` (a symbol list) | not covered (every case uses all variables) |
| skew-normal shocks (`M_.Skew_e`, new in 7.2 NEWS) | none | not an option | not covered |

## Checks (`checks_<m>.txt`)

12 sections per model. PASS/FAIL must hold; INFO is a measured fact. Result: **no FAIL in any of the four models** and no failed case. In brief:

1. the order-1 decision rule is identical in all cases (PASS, 0 to 3e-14; the other solvers and `loglinear` are INFO);
2. pruned = non-pruned decision rule (PASS, <= 1e-14);
3. `k_order_solver` at order 2 vs the default solver: 3.6e-14 (example1), 1.6e-13 (example2), 1.7e-13 (caldara); order 3 carries the same second-order terms as order 2 (`ghs2` too: 4e-14 to 2e-13);
4. layout of `g_i` vs `gh*`: PASS (1e-16): the polynomial built from `g_0..g_3` with the multiplicities of the manual equals the one built from `ghx, ghu, ghxx, ..., ghxss, ghuss`. **`g_1 = [ghx + ghxss/2, ghu + ghuss/2]` and `g_0 = ghs2/2` exactly (diff 0); `g_1` differs from `[ghx ghu]` at order 3** (max 7e-4 / 2e-3 / 1e-4 in the models) and equals it at order 2 (diff 0);
5. `simult_(exo_simul) = endo_simul` (PASS, 0); `exo_simul` identical across cases and equal to `transpose(randn(nxs,periods))*chol(Sigma_e)` from `mt19937ar` seed 0 (INFO, diff 0: **MATLAB reseeds at every `dynare` run, so the stream is deterministic but can not be reproduced by Julia: replay the file**);
6. zero shocks: order 1 stays at the steady state; with pruning the path converges to the closed form `ys + ghx*x2 + ghs2/2` with `x2 = (I-ghx_s)^-1*ghs2_s/2` (PASS, 5e-15 to 1e-28); without pruning it converges to a point that differs from the pruned one by 5e-8 to 2e-6 (INFO: the "stochastic steady state" of the non-pruned system; the difference is small but not zero);
7. IRF replay at order >= 2 from the CSV draws and `e1`: **diff 0** in all 7 recorded cases (PASS), and `e1` equals the (scaled) Cholesky column;
8. the draws are the same in all `c_*` cases (INFO: 1);
9. order-1 IRF = recursion with `ghx, ghu` (8.9e-16), `relative_irf` = `100*c_o1/cs(i,i)` (0), `irf_shocks=(e)` = the e-columns of `c_o1` (0, 6 of 12 series);
10. variance decomposition row sums: 100 (theoretical); simulated ones do not sum to 100 (67..334 in example1/2: shocks are correlated and the simulated decomposition shocks one at a time);
11. theoretical moments vs a 400000-period simulation: mean differences < 0.02 std, variance differences < 3.3% (example1/2), 4.5% (caldara) at orders 1, 2p, 3p: sampling error only;
12. `ar=8` returns 8 autocorrelation lags and its first 5 equal those of `a_o1` (0).

## Findings and surprises

* **The default order of `stoch_simul` in 7.2 is 2** and the preprocessor writes `order: 2` into the JSON of every statement, even when the `.mod` has no `order`. `stoch_simul;` therefore reaches Dynare.jl as order 2 (the code default `order = 1` of `StochSimulOptions` is only used by internal callers).
* At order 2 `oo_.mean` is not the steady state: without pruning `mean = ys + gamma_y{ar+3}` (`mean_correction` row); with pruning (orders 2 and 3) it is the pruned-system mean (for example1: `y` 1.08473 vs steady state 1.08068). The mean that Dynare.jl displays is the steady state.
* **`order=3` implies `k_order_solver`, but only in the MATLAB driver** the preprocessor generates (`options_.k_order_solver = true`); the JSON has no such key, so Dynare.jl has to set it itself.
* At order 3 **without pruning** MATLAB stores **no** theoretical moments (and IRFs/simulations use `k_order_simul`); with pruning it computes pruned-system moments.
* `g_1` is not `[ghx ghu]` at order 3 (the `ghxss/2`, `ghuss/2` terms are added): the relation `g_1 = [ghx + ghxss/2, ghu + ghuss/2]` and `g_0 = ghs2/2` hold exactly. A Julia comparison with `KOrderPerturbations` (whose arrays are in the same folded layout) should compare `g_i` directly, not `gh*`.
* The `ar` option of the preprocessor is `ar`; Dynare.jl reads `nar` and ignores `ar`.
* Order-1 IRFs use the lower Cholesky factor (not the diagonal): with correlated shocks they differ from Dynare.jl's `irfs!`.
* The variance decomposition from simulations (`periods > 0`) is computed shock by shock and does not sum to 100 when shocks are correlated or at order >= 2 (INFO in the checks).
* MATLAB R2026a crashes when it exits after the script finishes (SIGKILL / exit status 137): harmless.
* `dynare ... noclearall` keeps `M_`/`oo_` of the previous run: the driver clears the globals between cases (otherwise results leak from one case to the next).

## Cycle reduction (added 2026-12-21: `make_fixtures_cr.m`)

Same machine and versions as above (Apple M4, MATLAB R2026a, Dynare 7.2 arm64, 2026-12-21; line 2 of both CSVs).
Reproduce with `./run_matlab_cr.sh` (about 15 s of script time; MATLAB crashes at exit as above: the script
checks for its last line). It writes `fixtures_cr.csv` (model, case, status, MATLAB's error message with `,`
written `;`, options), `fixtures_cr_dr.csv` (the `oo_.dr` arrays of the cases that run, in the layout of
`fixtures_<model>_dr.csv` with a `model` column) and `<model>/cr_*.mod`. Models: `example1`, `fs2000`, `sw2007`
(their `common.inc`) and `nocurrent/` (written for this section: a variable `k` that appears only at `t-1` and
`t+1`). Tolerance: decision rules `1e-9 * max(1, |MATLAB|)` (`SS_TOL`); errors: Dynare.jl's message contains
MATLAB's. Test: stage 7 of `test_stoch_simul.jl`.

| case | `stoch_simul` options (plus `irf=0, nograph, nomoments`) | MATLAB 7.2 (all three models) |
|---|---|---|
| `cr_o1` | `order=1, dr=cycle_reduction` | runs; `ghx`, `ghu` within 2e-14 (example1) and 1.1e-13 (sw2007) of the generalized Schur rule |
| `cr_o1_tol12` | `dr_cycle_reduction_tol=1e-12` | runs |
| `cr_o2` | `order=2, dr=cycle_reduction` | runs (cycle reduction at order 1, then the order-2 solver; sw2007 is linear: order-1 arrays only) |
| `cr_tol16` | `dr_cycle_reduction_tol=1e-16` | error 403 "Cycle reduction converged to a solution that does not solve the matrix equation." (residual 2.3e-15, 1.6e-15, 3.1e-15 > 1e-16) |
| `cr_maxit1`, `cr_maxit3` | `dr_cycle_reduction_maxiter=1` / `3` | error 403 (residuals 0.91 / 0.31, 8.8e-3 / 1.4e-2, 0.56 / 0.16) |
| `cr_maxit6`, `cr_maxit8`, `cr_maxit9` | `dr_cycle_reduction_maxiter=6` / `8` / `9` | example1: 403, 401 "Cycle reduction reached the iteration limit. Try increasing maxit.", runs; fs2000: 401, runs, runs; sw2007: 403, 401, 401 |
| `cr_o2_kord`, `cr_o3` | `order=2, k_order_solver` / `order=3` | error "Option dr=cycle_reduction is not compatible with k_order_solver" (`k_order_pert.m:36-38`) |
| `nocurrent` `cr_o1` | `order=1, dr=cycle_reduction` | error "The cycle reduction algorithm can't be used when the coefficient matrix for current variables isn't invertible" (`dyn_first_order_solver.m:148-151`) |

What MATLAB does (read in `stochastic_solver/dyn_first_order_solver.m` and established by running the MEX,
`mex/matlab/.../cycle_reduction.mexmaca64`; its Fortran source is not installed, so the rules below are
inferred from runs, not read):
* `dyn_first_order_solver.m:161` calls `cycle_reduction(A1, B1, C1, dr_cycle_reduction_tol, dr_cycle_reduction_maxiter)`.
  The MEX takes the fifth argument as the iteration limit and always checks the residual
  `norm(A0 + A1*X + A2*X^2, 1)` of its solution against the tolerance (error 403 when it is larger).
* With `dr_cycle_reduction_maxiter = k` it makes up to `k + 1` reduction steps, as the `.m` version in
  `matlab/missing/mex/cycle_reduction/` (its counter starts at 0): on three random 6x6 problems (a scratch
  run, not kept), `k = 5` succeeds where `A0` is still above the tolerance after 5 steps and below it
  after 6; in the cases above, example1 needs `k = 9` and fs2000 `k = 8`, one less than the Julia kernel.
* At the iteration limit it computes `X` from the last step and reports error 403 if its residual is
  above the tolerance, error 401 otherwise (the same random problems: 403 while the residual of the
  last `X` printed by the MEX exceeds the tolerance, 401 after; `cr_maxit6`/`8`/`9` above).
* Default tolerance 1e-7 (`default_option_values.m:763`), default limit 100.
* `cr_o1_tol12` and `cr_o1` give the same rule, to the last digit (both converge; the criterion is on `A0` and `A2`).

Dynare.jl (`cycle_reduction_first_order!` in `src/perturbations.jl`): the kernel is
PolynomialMatrixEquations' `cyclic_reduction!` (unchanged), given `dr_cycle_reduction_maxiter + 1` steps.
Dynare.jl computes the residual of its solution from the matrices LinearRationalExpectations passes it
(the dynamic equations after the elimination of the static variables, as MATLAB's `Q'*jacobia`; the
1-norm does not depend on the ordering of rows and columns) and raises MATLAB's 403 message; when the
kernel stops at the iteration limit (it throws `UnstableSystemException`/`UndeterminateSystemException`)
Dynare.jl computes the MEX's `X` from the kernel's last step and its residual, and raises 403 or 401 as
the MEX does. The kernel's convergence test sums the absolute values of `A0` (MATLAB: the 1-norm, the
largest column sum), which can make it stop one step later than MATLAB near the tolerance.

Results (2026-12-21, Julia 1.12, Apple M4): stage 7, all pass (counts in the lead's report). Decision
rules within 2.5e-14 (sw2007), 7.8e-15 (fs2000), 6.9e-15 (example1, order 2 included); the error cases
give MATLAB's messages. Dynare.jl's residuals at convergence (`cr_o1_tol12`): 1.9e-15 (example1), 6.1e-16
(fs2000), 1.9e-15 (sw2007), against MATLAB's 2.3e-15, 1.6e-15, 3.1e-15 (printed by the MEX in
`cr_tol16`): the same order, other last bits. In `cr_tol16` the residual check fires in Dynare.jl; in
`cr_maxit1` and `cr_maxit3` the iteration-limit branch.

## Not covered / unverified

* `qz_criterium`, `qz_zero_threshold`, `solve_algo`, `partial_information`, `simul_replic > 1`, `symbol_list`, skew-normal shocks, `bandpass_filter` with a user band, plotting options. Models with unit roots or `histval`/`initval` interactions are not in the set.
* Order 3 theoretical moments of the non-pruned system do not exist in MATLAB, so there are none to compare.
* Cycle reduction: the NaN/Inf branch (MATLAB 402) has no case; the MEX's rules at the iteration limit are
  inferred from runs (its source is not installed).
* Whether MATLAB Dynare 7.2 on x86_64 gives the same last bits: fixtures come from the arm64 machine only.
* The 7.0 jll preprocessor JSON was not diffed against 7.2 (could not be run outside Julia).
* Thinning (size budget about 2.6 MB of fixtures): decision-rule arrays are written for 4 cases only; moments of option cases that duplicate `a_o1` are not repeated; draws of `irf.m` are stored once; paths 100 periods, `simult_` 60 periods; the statistical IRFs have 30 periods.

## Git

`*.m` files are ignored by `test/.gitignore`; this folder's `.gitignore` re-includes them (`!*.m`). The CSVs are
tracked through the root `.gitignore` negation `!test/parity/**/*.csv`. Nothing needs `git add -f`
(`git check-ignore -v` on the files confirms: `.m` -> `.gitignore:2:!*.m`; `.csv` -> `.gitignore:34:!test/parity/**/*.csv`;
`.mod`, `.inc`, `.sh`, `.txt`, `.md` are not ignored).
