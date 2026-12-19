# Porting status: Dynare.jl vs MATLAB Dynare 7.2

Every command and block in the Dynare 7.2 reference manual (`the-model-file.html`), in
manual order. Agents: read this at the start of each task and update it in the same commit
as the work. See CLAUDE.md for the rules.

Status values:
- `ported`: parity test against MATLAB Dynare 7.2 passes (name it in the Parity test column).
- `partial`: a handler exists in `src/DynareParser.jl`, but options are incomplete and/or
  there is no parity test yet.
- `preprocessor`: declaration or model block; the preprocessor puts it in the JSON and
  Dynare.jl reads it from there. Julia-side support not yet verified.
- `missing`: no handler; Dynare.jl stops with "Unrecognized statement".

Initial version (2026-12-19) built from the manual and the parser source. No parity tests
exist yet, so nothing is `ported`. The step-0 baseline (2026-12-19, M4 Mac mini, Julia 1.12.5)
is in `BASELINE.md`. Statuses below were not changed by it. Note that on this machine
`Pkg.test()` stopped before running any test (Pardiso extension; fixed on branch
`fix/pardiso-no-mkl`). Order-1 `stoch_simul` fails on
aarch64, and by inspection (not run) so does the estimation path (see the end of this file).

| Command / block | Kind | Status | Track | Parity test | Notes |
|---|---|---|---|---|---|
| `var` | command | preprocessor |  | |  |
| `varexo` | command | preprocessor |  | |  |
| `varexo_det` | command | preprocessor |  | |  |
| `parameters` | command | preprocessor |  | |  |
| `change_type` | command | preprocessor |  | |  |
| `var_remove` | command | preprocessor |  | |  |
| `predetermined_variables` | command | preprocessor |  | |  |
| `trend_var` | command | preprocessor |  | |  |
| `log_trend_var` | command | preprocessor |  | |  |
| `model_local_variable` | command | preprocessor |  | |  |
| `external_function` | command | preprocessor |  | |  |
| `model` | block | preprocessor |  | |  |
| `model_options` | command | preprocessor |  | |  |
| `model_remove` | command | preprocessor |  | |  |
| `model_replace` | block | preprocessor |  | |  |
| `write_latex_original_model` | command | missing |  | |  |
| `write_latex_dynamic_model` | command | missing |  | |  |
| `write_latex_static_model` | command | missing |  | |  |
| `write_latex_steady_state_model` | command | missing |  | |  |
| `initval` | block | partial |  | |  |
| `endval` | block | partial |  | |  |
| `histval` | block | partial |  | |  |
| `resid` | command | missing |  | |  |
| `initval_file` | command | partial |  | |  |
| `histval_file` | command | missing |  | |  |
| `shocks` | block | partial |  | |  |
| `mshocks` | block | missing |  | |  |
| `heteroskedastic_shocks` | block | missing |  | |  |
| `dsample` | command | missing |  | |  |
| `steady` | command | partial |  | | README: includes numerical solution. |
| `homotopy_setup` | block | partial |  | | JSON statement name: `homotopy`. |
| `steady_state_model` | block | preprocessor |  | | Exercised by test/models/example3ss. |
| `check` | command | partial |  | |  |
| `model_diagnostics` | command | missing |  | |  |
| `model_info` | command | missing |  | |  |
| `print_bytecode_dynamic_model` | command | missing |  | |  |
| `print_bytecode_static_model` | command | missing |  | |  |
| `perfect_foresight_setup` | command | partial |  | | README: only some options. |
| `perfect_foresight_solver` | command | partial |  | | README: only some options (incl. lmmcp). |
| `simul` | command | missing |  | | Deprecated alias of perfect_foresight_setup + perfect_foresight_solver. |
| `perfect_foresight_with_expectation_errors_setup` | command | missing |  | |  |
| `perfect_foresight_with_expectation_errors_solver` | command | missing |  | |  |
| `perfect_foresight_controlled_paths` | block | missing |  | |  |
| `shock_paths` | block | missing |  | |  |
| `database` | command | missing |  | |  |
| `stoch_simul` | command | partial | A | | Track A. README: only order=1. Code calls KOrderPerturbations.jl and has order-2 display; IRFs only at order 1. |
| `extended_path` | command | missing |  | |  |
| `occbin_constraints` | block | missing | B | | Track B (OccBin). MATLAB: matlab/+occbin/. |
| `occbin_setup` | command | missing | B | | Track B (OccBin). MATLAB: matlab/+occbin/. |
| `occbin_solver` | command | missing | B | | Track B (OccBin). MATLAB: matlab/+occbin/. |
| `occbin_graph` | command | missing | B | | Track B (OccBin). MATLAB: matlab/+occbin/. |
| `occbin_write_regimes` | command | missing | B | | Track B (OccBin). MATLAB: matlab/+occbin/. |
| `varobs` | command | preprocessor |  | | Used by estimation; check how it is read. |
| `observation_trends` | block | preprocessor |  | |  |
| `estimated_params` | block | partial |  | |  |
| `estimated_params_init` | block | partial |  | |  |
| `estimated_params_bounds` | block | missing |  | |  |
| `estimated_params_remove` | block | missing |  | |  |
| `estimation` | command | partial | B | | Track B goal: estimation with OccBin (inversion filter, piecewise Kalman filter). |
| `data` | command | missing |  | |  |
| `filter_initial_state` | block | missing |  | |  |
| `bvar_density` | command | missing |  | |  |
| `bvar_irf` | command | missing |  | |  |
| `matched_moments` | block | missing |  | |  |
| `matched_irfs` | block | missing |  | |  |
| `matched_irfs_weights` | block | missing |  | |  |
| `method_of_moments` | command | missing |  | |  |
| `model_comparison` | command | missing |  | |  |
| `shock_decomposition` | command | missing |  | |  |
| `shock_groups` | block | missing |  | |  |
| `realtime_shock_decomposition` | command | missing |  | |  |
| `plot_shock_decomposition` | command | missing |  | |  |
| `init2shocks` | block | missing |  | |  |
| `initial_condition_decomposition` | command | missing |  | |  |
| `squeeze_shock_decomposition` | command | missing |  | |  |
| `calib_smoother` | command | partial |  | |  |
| `forecast` | command | missing |  | |  |
| `conditional_forecast` | command | missing |  | |  |
| `conditional_forecast_paths` | block | missing |  | |  |
| `plot_conditional_forecast` | command | missing |  | |  |
| `bvar_forecast` | command | missing |  | |  |
| `smoother2histval` | command | missing |  | |  |
| `planner_objective` | command | partial |  | |  |
| `evaluate_planner_objective` | command | missing |  | |  |
| `ramsey_model` | command | partial |  | |  |
| `ramsey_constraints` | block | partial |  | |  |
| `ramsey_policy` | command | missing |  | |  |
| `discretionary_policy` | command | missing |  | |  |
| `osr` | command | missing |  | |  |
| `osr_params` | command | missing |  | |  |
| `optim_weights` | block | missing |  | |  |
| `osr_params_bounds` | block | missing |  | |  |
| `sensitivity` | command | missing |  | |  |
| `irf_calibration` | block | missing |  | |  |
| `moment_calibration` | block | missing |  | |  |
| `identification` | command | missing |  | |  |
| `markov_switching` | command | missing |  | |  |
| `svar` | command | missing |  | |  |
| `sbvar` | command | missing |  | |  |
| `svar_identification` | block | missing |  | |  |
| `ms_estimation` | command | missing |  | |  |
| `ms_simulation` | command | missing |  | |  |
| `ms_compute_mdd` | command | missing |  | |  |
| `ms_compute_probabilities` | command | missing |  | |  |
| `ms_irf` | command | missing |  | |  |
| `ms_forecast` | command | missing |  | |  |
| `ms_variance_decomposition` | command | missing |  | |  |
| `epilogue` | block | preprocessor |  | |  |
| `heterogeneity_dimension` | command | missing |  | |  |
| `heterogeneity_load_steady_state` | command | missing |  | |  |
| `heterogeneity_compute_steady_state` | command | missing |  | |  |
| `heterogeneity_solve` | command | missing |  | |  |
| `heterogeneity_simulate` | command | missing |  | |  |
| `var_model` | command | missing |  | |  |
| `trend_component_model` | command | missing |  | |  |
| `var_expectation_model` | command | missing |  | |  |
| `pac_model` | command | missing |  | |  |
| `pac_target_info` | block | missing |  | |  |
| `rplot` | command | missing |  | |  |
| `dynatype` | command | missing |  | |  |
| `dynasave` | command | missing |  | |  |
| `verbatim` | block | partial |  | |  |
| `set_dynare_seed` | command | missing |  | |  |
| `save_params_and_steady_state` | command | partial |  | |  |
| `load_params_and_steady_state` | command | partial |  | |  |
| `compilation_setup` | command | missing |  | |  |

## Other statement names in the preprocessor's JSON (not listed as commands in the manual)

| JSON statement | Notes |
|---|---|
| `deterministic_trends` | Handled in `DynareParser.jl` (sets `has_trends`). Not in the 7.2 manual's command list. |
| `native` | Lines the preprocessor passes through unparsed; Dynare.jl evaluates them as Julia. |
| `param_init` | Parameter assignments in the `.mod` file (e.g. `alpha = 0.33;`). |

## Known discrepancies between MATLAB 7.2 and Dynare.jl

Found in the step-0 baseline (2026-12-19). Details and output are in `BASELINE.md`.

- **Preprocessor: the pinned jll is not 7.0-equivalent.** `DynarePreprocessor_jll` v7.0.0+0
  (built from preprocessor revision `e4ba461`) rejects the `skew` keyword in `shocks`, which
  NEWS.md lists as new in Dynare 7.0. Inference: it was built from a revision older than the
  7.0 release. This contradicts the CLAUDE.md §3 assumption that the JSON matches.
- **Preprocessor JSON schema, jll vs 7.2** (fs2000, example1, rbc_occbin):
  - The statements, equations and derivative expressions are the same, and so are the
    generated `model/julia/*.jl` files.
  - 7.2 drops `model_info.NNZDerivatives`. `src/DynareParser.jl:454` requires it, so
    Dynare.jl fails on 7.2 output with `KeyError` (observed on example1pf).
  - 7.2 adds `skewness` to `shocks` statements.
  - 7.2 no longer writes `DynamicParamsDerivs.jl` / `StaticParamsDerivs.jl`. Unused in
    `src/` today.
  - `dynamic.json` / `static.json` changed from `nrows`/`ncols` plus `row`/`col` to
    `dims` plus `indices`, with a different column layout. Dynare.jl does not read these files.
  - The `occbin_constraints` JSON is identical in both.
- **aarch64 (Apple silicon) only:** FastLapackInterface refuses Schur decompositions with a
  `select` function on aarch64. LinearRationalExpectations' `extended_lyapd!` uses one, so
  `stoch_simul` (order 1) fails when computing theoretical moments, and so does the
  estimation path, by inspection (`src/estimation/estimation.jl:630`,
  `src/filters/kalman/kalman.jl:278`). The fix belongs in a sibling package.
- **aarch64 / this machine:** Pardiso has no back end (no MKL on Apple silicon, Panua not
  installed). MKL_jll 2025.2, the version resolved here, only ships x86_64 Linux and Windows
  builds, so this applies to Intel Macs too. `ext/PardisoSolver.jl` used to throw at load,
  which stopped `Pkg.test()`. Fixed on branch `fix/pardiso-no-mkl`: the solver is created on
  first use, the extension always loads, and asking for Pardiso without MKL raises a clear
  error. Since the fix, `Pkg.test()` runs until the sparse-grid error (BASELINE.md, Error A).
  Pardiso's only caller is the `NLsolve` branch of `dynare_nonlinear_solvers`
  (`src/dynare_nonlinear_solvers.jl:34-37`). By inspection, that branch can't run anyway: it
  uses undefined `df` and `result`.

