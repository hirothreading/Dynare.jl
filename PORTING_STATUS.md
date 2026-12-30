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

Initial version (2026-12-19) built from the manual and the parser source. Parity tests now
exist for several commands (Parity test column). `ported` so far (2026-12-20, option audit of
phase 1): `occbin_constraints`, `occbin_setup`. The step-0 baseline (2026-12-19, M4 Mac mini, Julia 1.12.5)
is in `BASELINE.md`. Statuses below were not changed by it. Note that on this machine
`Pkg.test()` stopped before running any test (Pardiso extension; it now fails gracefully
without MKL, see below). The aarch64 Schur failure in order-1 `stoch_simul` is fixed in a fork
of LinearRationalExpectations, used through `[sources]` in `Project.toml` (see the end of this
file).

| Command / block | Kind | Status | Track | Parity test | Notes |
|---|---|---|---|---|---|
| `var` | command | preprocessor |  | |  |
| `varexo` | command | preprocessor |  | |  |
| `varexo_det` | command | partial |  | `test/parity/forecast/test_forecast.jl` (small_det, det2, det2_short, det2_noperiods, det_xshock, det_bwd; tolerance 1e-9); `test/parity/varexo_det_order2/test_varexo_det_order2.jl` (order 2: o2_det1, o2_det1_list, o2_det1_short, o2_det1_pruning, o2_det2, o2_aux, o2_noshock, o2_det1_o3, o2_det1_korder, o2_det1_o1_korder, small_det_o2, small_det_o3; tolerance 1e-9) | Ported 2026-12-21 from matlab/stochastic_solver/stochastic_solvers.m, simult_varexo_det.m, +forecasts/run.m, perfect-foresight-models/make_ex_.m. Order 1: `stoch_simul` (`dr.ghud`, `dr.exo_det_length`, within 3.3e-16 of MATLAB; moments, IRFs and simulations ignore varexo_det, as in MATLAB), `forecast` (path of `make_ex_`, mean with anticipated `ghud`, bands, `Exogenous`, within 3.1e-16), `steady` and `check` (at `initval`'s values of the deterministic exogenous variables). MATLAB's errors for purely backward and purely forward models (forward: `@test_broken`, Dynare.jl can't load a purely forward model at all: `assemble_lead_lag_incidence_2` is undefined, an older bug). **Order 2 (2026-12-23, `src/varexo_det_order2.jl`)**: `stoch_simul` computes `dr.ghxud`, `ghuud`, `ghudud` (the cells `j <= i`) as stochastic_solvers.m, line by line including two apparent slips of MATLAB's recursion (zero shock rows in `zu`; the extra lead term in the `ghudud` loop only; README of the test folder), within 5e-13 of MATLAB (whole decision rule within 7.5e-13); the second derivatives of the model are now evaluated at the varexo_det steady state; theoretical moments (also with `pruning`) as MATLAB (they ignore varexo_det); `forecast` at order 2: the zero-shock path with the varexo_det terms and the simulated bands (MATLAB's draws replayed, within 1e-13), simulated over the whole deterministic path (`max(horizon, rows - maximum_lag)` periods, as MATLAB). MATLAB's errors reproduced: order 2 with `pruning` at `forecast`; order 3 and `k_order_solver` (at orders 1 and 2) at `stoch_simul`, also order 3 on a linear model ("k_order_pert was unable to compute the solution": the MEX fails, pydynare #959; before, Dynare.jl solved order 1 with `k_order_solver` on a varexo_det model); the zero-Hessian fallback to order 1 on a linear model, after which `forecast` stops (MATLAB: `Unrecognized field name "ghs2"`). Not reproduced: MATLAB's mislabelled order-2 `Mean` with a variable list (#368, Known discrepancies). Clear errors: measurement-error bands with varexo_det at order 2 (no fixture), `loglinear`, `endval`, dates in deterministic shocks, perfect foresight, estimation, OccBin, `calib_smoother`. Leads and lags of a varexo_det are rejected by the preprocessor. Not tested: `steady_state_model`, `histval`, measurement errors, order-2 IRFs and simulations (smoke test only: random). 2026-12-28: `det_fwd` (a purely forward model) gives MATLAB's error too. |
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
| `write_latex_original_model` | command | ported |  | `test/parity/latex` (the `.tex` text against MATLAB's files) | 2026-12-28. The preprocessor's own file: with `language=julia` neither binary writes it, so `write_latex_model_files` (`src/DynarePreprocessor.jl`) runs the preprocessor again in MATLAB mode in a temporary folder and copies the `.tex` files to `<model>/latex/`; only when the file has such a command. `write_equation_tags` is the preprocessor's. |
| `write_latex_dynamic_model` | command | ported |  | `test/parity/latex` (the `.tex` text against MATLAB's files) | 2026-12-28. The preprocessor's own file: with `language=julia` neither binary writes it, so `write_latex_model_files` (`src/DynarePreprocessor.jl`) runs the preprocessor again in MATLAB mode in a temporary folder and copies the `.tex` files to `<model>/latex/`; only when the file has such a command. `write_equation_tags` is the preprocessor's. |
| `write_latex_static_model` | command | ported |  | `test/parity/latex` (the `.tex` text against MATLAB's files) | 2026-12-28. The preprocessor's own file: with `language=julia` neither binary writes it, so `write_latex_model_files` (`src/DynarePreprocessor.jl`) runs the preprocessor again in MATLAB mode in a temporary folder and copies the `.tex` files to `<model>/latex/`; only when the file has such a command. `write_equation_tags` is the preprocessor's. |
| `write_latex_steady_state_model` | command | ported |  | `test/parity/latex` (the `.tex` text against MATLAB's files) | 2026-12-28. The preprocessor's own file: with `language=julia` neither binary writes it, so `write_latex_model_files` (`src/DynarePreprocessor.jl`) runs the preprocessor again in MATLAB mode in a temporary folder and copies the `.tex` files to `<model>/latex/`; only when the file has such a command. `write_equation_tags` is the preprocessor's. |
| `write_latex_definitions` | command | ported |  | `test/parity/latex` (the `.tex` text against MATLAB's files) | 2026-12-28. From matlab/latex/write_latex_definitions.m (`src/latex_write.jl`). A native line in the JSON. |
| `write_latex_parameter_table` | command | ported |  | `test/parity/latex` (the `.tex` text against MATLAB's files) | 2026-12-28. From matlab/latex/write_latex_parameter_table.m. |
| `write_latex_prior_table` | command | ported |  | `test/parity/latex` (the `.tex` text against MATLAB's files) (but the date line) | 2026-12-28. From matlab/latex/write_latex_prior_table.m. The file is `<fname>_priors_table.tex` (the manual says `_latex_priors_table.tex`). |
| `collect_latex_files` | command | ported |  | `test/parity/latex` (the `.tex` text against MATLAB's files); the binder of Smets and Wouters compiles with `pdflatex` from MATLAB's files and from Dynare.jl's (once, not in the suite) | 2026-12-28. From matlab/latex/collect_latex_files.m. Dynare.jl writes no TeX loaders for figures, so its binder can list fewer files than MATLAB's. |
| `initval` | block | partial |  | through `steady_check`, `perfect_foresight` | Sets MATLAB's `oo_.steady_state` (start of `steady`, terminal point without `steady`). |
| `endval` | block | partial |  | `perfect_foresight` s04–s08, h*, e02/e03 (`learnt_in`) | Initial steady state = the current one when `endval` is read (MATLAB `oo_.initial_steady_state`); variables not set keep their current value. `endval(learnt_in=)` for expectation errors. |
| `histval` | block | ported |  | `test/parity/small_commands/test_small_commands.jl` (`hv_*`), `test/parity/forecast` (`fs_fc_histval`), `test/parity/conditional_forecast` (`fs_cf_cal_histval`), `perfect_foresight` s09, t_s09 | As MATLAB 7.2, endogenous variables not set in the block are 0 in levels (before 2026-12-21 Dynare.jl left them at the steady state for `stoch_simul`, `forecasting!` and `perfect_foresight!`: behaviour change). Values of exogenous variables now go to the exogenous columns (they were written into endogenous columns). |
| `resid` | command | ported |  | `test/parity/resid` (12 cases; text, values, names, state unchanged) | `src/resid.jl`; `non_zero` stays set for the run; complementarity-condition header and Ramsey/discretionary equation selection not covered. |
| `initval_file` | command | ported |  | `test/parity/perfect_foresight` v01-v28 (`make_fixtures_ivf.m`: 13 runs, 9 error cases; 139 checks) | Ported 2026-12-21 from matlab/histvalf_initvalf.m, perfect-foresight-models/make_y_.m and make_ex_.m (Dynare 7.2; there is no `initvalf.m`). Options `datafile`, `filename`, `first_obs`, `last_obs`, `nobs`, `first_simulation_period`, `last_simulation_period`, as numbers or dates; `perfect_foresight_setup` uses the series and, without a `periods` option, the periods the file leaves. `nobs` works only with `first_obs` and a consistent `last_obs`, as MATLAB 7.2's code (not the manual; Known discrepancies). `series =`, `.xls` and `.xlsx` raise errors. Not supported in `perfect_foresight_with_expectation_errors_setup` (as before). Not tested: models with auxiliary lag variables, the formats of dated error messages. |
| `histval_file` | command | ported |  | `test/parity/small_commands/test_small_commands.jl` (`hvf_*`: csv with and without dates, `.m`, `.mat` in both layouts, the file written by `smoother2histval`) | Ported 2026-12-21 from matlab/histvalf.m, histvalf_initvalf.m (`src/initialization.jl`). Options `datafile`, `filename` (deprecated, with the warning), `first_obs`, `last_obs`, `first_simulation_period`. Raise an error: `series`, `nobs`, `last_simulation_period`, and `.xls`/`.xlsx` files (no spreadsheet reader among the dependencies; `hvf_xlsx` is `@test_broken`). Untested: date-valued options. |
| `shocks` | block | partial |  | `perfect_foresight` s01, s02, s08; `test/parity/shocks_overwrite/test_shocks_overwrite.jl` | Deterministic shocks stored as declared and applied at `perfect_foresight_setup` (several blocks accumulate; `overwrite` resets the deterministic shocks, `Sigma_e`, the correlation matrix, the covariance matrix of the measurement errors and its correlation matrix before the block, as the 7.2 preprocessor's driver, also for a block with deterministic shocks only, since 2026-12-23; `test/parity/shocks_overwrite`: small model with stoch_simul's theoretical moments and conditional variance decomposition, Smets and Wouters (2007) with measurement errors and the log likelihood at fixed parameters, within 4.2e-14; also a copy of DSGE_mod's McCandless (2008) chapter 9, the one DSGE_mod model with `shocks(overwrite)`; `mshocks(overwrite)` resets the deterministic shocks only, as MATLAB, case `so_mshocks`); dates with `first_simulation_period`; `learnt_in`. OccBin: | `shocks(surprise)` is stored for OccBin (`src/occbin/occbin.jl`); checked through `test/parity/occbin_solver` (rbc_occbin and a variant with the constraints swapped: two constraints; NKM: one). Covariance consistency (`check_model.m`): `test/parity/covariance_checks`. |
| `mshocks` | block | ported |  | `perfect_foresight` s03 | `relative_to_initval` supported (untested). |
| `heteroskedastic_shocks` | block | ported |  | `test/parity/heteroskedastic` (45 MATLAB runs: Smets and Wouters, fs2000, a unit-root model, NKM with the OccBin PKF) | 2026-12-28. Ported from matlab/kalman/get_Qvec_heteroskedastic_filter.m, estimation/dynare_estimation_init.m, dsge_likelihood.m, kalman/DsgeSmoother.m, the filters and smoothers they call and +occbin/kalman_update_algo_1.m, _3.m (`src/estimation/heteroskedastic.jl`). Values, scales, several blocks (the last entry counts), `overwrite`, rows or dates (dates: 7.2 preprocessor). Option `heteroskedastic_filter` of `estimation`, `calib_smoother` and the shock decompositions (there: 7.2 preprocessor); it stays set for the commands that follow, as in MATLAB. With OccBin: the piecewise Kalman filter and its smoother; the inversion filter ignores the block, as MATLAB's (a line says so). |
| `dsample` | command | ported |  | `test/parity/small_commands/test_small_commands.jl` | From matlab/dsample.m, dyn2vec.m (`src/small_commands.jl`). Only `dyn2vec` uses the sample, as in MATLAB. |
| `steady` | command | ported |  | `test/parity/steady_check` (48 cases) | MATLAB 7.2 `steady.m`/`evaluate_steady_state.m`: a complete `steady_state_model` block (values used, residual check max-abs vs tolf, no solver; `nocheck` skips the check), parameters set by the block, numerical solver (`trust_region.m` port; block decomposition for solve_algo 2/4/13/14), homotopy modes 1–3 and `homotopy_force_continue`. Options: all of the manual; `solve_algo` 3, 5, 10, 11 and `fsolve_options` raise an error; `markowitz` accepted (no effect, as MATLAB without bytecode). External `<model>_steadystate.m`: clear error (convert to a `steady_state_model` block). Failure: `DynareSteadyStateError` with the residuals. a06–a08 (solve_algo 6–8 from example3ss's initval): MATLAB's Newton goes through complex values to the trivial root; Dynare.jl follows it in MATLAB's complex arithmetic (2026-12-22) and the cases are tested. `nocheck` persists after `steady(nocheck)`, as MATLAB's `options_.steadystate.nocheck` (stochastic_solver/resol.m): later evaluations of a `steady_state_model` block, in `stoch_simul` and the smoother, don't check it either (`test/parity/trend_models`, 2026-12-21). `noprint` (and `print`) stays in force for the commands that follow, as MATLAB's `options_.noprint` (2026-12-24, `test/parity/noprint`). With `ramsey_model`: `evaluate_ramsey_steady_state!`, tested by `test/parity/ramsey_steady` (the options `maxit` and `nocheck` have no effect on that path, as in MATLAB; a warning for `maxit`). |
| `homotopy_setup` | block | partial |  | | JSON statement name: `homotopy`. |
| `steady_state_model` | block | ported |  | `test/parity/steady_check` (b01, b03-b07, p01-p06), `test/parity/resid`, `test/test_steadystate.jl` | Complete blocks and blocks that set parameters as MATLAB 7.2. **Deliberate difference, partial blocks** (a block that does not assign every endogenous variable): Dynare.jl solves the unassigned variables numerically from their `initval` values, re-evaluating the block at each iterate (a documented Dynare.jl feature, `solve_partial_block!`); MATLAB 7.2 raises an error (fixtures b03, p03), so those two cases are compared with MATLAB's steady state of the same model from the complete-block cases (b01, p04). With `nocheck` a partial block behaves as in MATLAB (block values, the others at `initval`, no solve; p01, p05). With `ramsey_model` the block is conditional on `instruments`; without `instruments` a partial block is solved numerically, as for other models (MATLAB: info 85). |
| `check` | command | ported |  | `test/parity/steady_check` (eigenvalues of 30 cases, counts, rank) | `dynare_check!` (`src/check.jl`): eigenvalues from LinearRationalExpectations' `first_order_solver!`, rank condition from its Schur vectors; printed as MATLAB; `Dynare.check_results(context)`. Option `solve_algo` supported, `qz_zero_threshold` raises an error. Eigenvalues of modulus >= 1e6 (Inf in MATLAB) are only counted. `noprint` (and `print`) stays in force for the commands that follow, as MATLAB's `options_.noprint` (2026-12-24, `test/parity/noprint`). |
| `model_diagnostics` | command | ported |  | `test/parity/model_info` (text line by line, ranks and singular values 1e-9) | Ported from matlab/model_diagnostics.m, display_problematic_vars_Jacobian.m, test_for_deep_parameters_calibration.m, compute_nullspace.m (`src/model_info.jl`). Stores nothing in MATLAB; here `context.workspaces[:model_diagnostics]` (`ModelDiagnosticsResults`). No option. `model(block)`: whole Jacobian, by blocks with the keyword `block = true`. External `_steadystate.m`: clear error (2026-12-28) |
| `model_info` | command | ported |  | `test/parity/model_info` (text line by line; blocks exactly) | Ported from matlab/model_info.m, subst_auxvar.m (`src/model_info.jl`). `block_static`, `block_dynamic`, `incidence`; the blocks are those of the preprocessor binary that ran, read from its bytecode. Stores nothing in MATLAB; here `context.workspaces[:model_info]` (`ModelInfoResults`) (2026-12-28) |
| `print_bytecode_dynamic_model` | command | missing |  | `test/parity/small_commands2` (the error) | 2026-12-28: a clear error naming the command (bytecode files: nothing to port). |
| `print_bytecode_static_model` | command | missing |  | `test/parity/small_commands2` (the error) | 2026-12-28: a clear error naming the command. |
| `perfect_foresight_setup` | command | ported |  | `test/parity/perfect_foresight` (setup_endo/setup_exo/terminal of groups s, g) | `periods`, `first/last_simulation_period`, `datafile` (CSV twin), `endval_steady`, `endval_steady_nocheck` (rejected by the 7.0 jll: s07 `@test_broken`). Without `steady` the terminal point is the `initval` point (MATLAB). |
| `perfect_foresight_solver` | command | ported |  | `test/parity/perfect_foresight` (o*, h*, t*, g*, l01) | Port of `perfect_foresight_solver.m` (homotopy loop and both linearization fallbacks) and `sim1.m` (Newton, same iterations and errors as MATLAB), `sim1_lbj` stopping rule, `sim1_linear`, purely backward/forward/static, `stack_solve_algo` 0,1,6,7,8,9,10 (2,3,4,5 raise), `lmmcp` (and `stack_solve_algo=7, solve_algo=10`) with a port of MATLAB's LMMCP solver since 2026-12-27 (l01, o52 at 1e-9; g04 `@test_broken`, its first Newton solve); `solve_algo=11` is PATH (PATHSolver). Results: `Dynare.deterministic_simulation(context)` (status, error, iterations, homotopy). The 7.0 jll rejects `allow_nonfinite_values` and `preconditioner` (o31, o40–o44 `@test_broken`). Since 2026-12-21 (pydynare #965/#967, #230): the Newton step of `sim1` as `lin_solve.m` (a zero step when `norm(res) < sqrt(eps)`, non-finite entries zeroed), so `t_s04` and `t_g01` take MATLAB's 20 and 3 homotopy iterations and are tested; `lmmcp`: `error` with the residuals of the variables at a bound zeroed, as MATLAB reports it. `noprint` (and `print`) stays in force for the commands that follow, as MATLAB's `options_.noprint` (2026-12-24, `test/parity/noprint`). |
| `simul` | command | ported |  | s12 | Deprecated alias (warning). `noprint` (and `print`) stays in force for the commands that follow, as MATLAB's `options_.noprint` (2026-12-24, `test/parity/noprint`). |
| `perfect_foresight_with_expectation_errors_setup` | command | ported |  | `test/parity/perfect_foresight` e01-e15 (paths, `oo_.pfwee` info) | Re-ported 2026-12-21 from the `.m` file: `periods`, `first_simulation_period`, `last_simulation_period`, dates in `learnt_in` and in periods, `datafile` (CSV in the manual's format), `endval_steady_nocheck` (rejected by the pinned preprocessor: e07 `@test_broken`), `histval`, `mshocks(learnt_in)`, add and multiply, `endval` with `+=`/`*=`. The blocks `perfect_foresight_controlled_paths` and `shock_paths` (2026-12-28, their own rows). Not supported: `initval_file` (MATLAB refuses it too). |
| `perfect_foresight_with_expectation_errors_solver` | command | ported |  | `test/parity/perfect_foresight` e01-e15 | The options of `perfect_foresight_solver` and `constant_simulation_length`; paths within 2.7e-12 at the default `tolf`. The marginal-linearization fallback carries on after period 1 as in MATLAB (the partial simulations of the period before; 2026-12-28, `test/parity/controlled_paths`, `ee_marginal_*`, `growth_ee_marglin*`), except with `constant_simulation_length` (an error). `noprint` (and `print`) stays in force for the commands that follow, as MATLAB's `options_.noprint` (2026-12-24, `test/parity/noprint`). |
| `perfect_foresight_controlled_paths` | block | ported |  | `test/parity/controlled_paths` (113 cases, 1e-9) | Ported 2026-12-28 from `controlled_paths_by_period.m`, `controlled_paths_substitute_stacked_jacobian.m` and the branches of `perfect_foresight_setup.m`, `perfect_foresight_solver.m`, `perfect_foresight_solver_core.m`, `sim1.m`, `sim1_lbj.m`, `sim1_linear.m`, `solve_stacked_problem.m` and the two expectation-errors files. `stack_solve_algo` 0, 1, 6, 7, 8 compared with MATLAB (9 and 10 run the code of 0). MATLAB's errors: `lmmcp`, `endogenous_terminal_period`, `stack_solve_algo=7` with `linear_approximation`, purely backward/forward/static models, `constant_simulation_length`. `learnt_in` needs the 7.2 preprocessor: the pinned one drops it from the JSON, and the expectation-errors setup stops with an error. |
| `shock_paths` | block | ported |  | `test/parity/shock_paths` (89 cases; the values of the block equal to MATLAB's, paths 1e-9) | Ported 2026-12-28 from the `M_.shock_paths` branches of `make_ex_.m`, `perfect_foresight_setup.m`, `perfect_foresight_solver.m`, `perfect_foresight_with_expectation_errors_setup.m` and from the functions `+<model>/shock_paths_<i>.m` that the 7.2 preprocessor writes (`src/perfectforesight/shock_paths.jl`). Needs the 7.2 preprocessor (`DYNARE_PREPROCESSOR`): with the pinned one an error that says so. `var` stanzas (periods, ranges, `end`, dates), `exogenize`/`endogenize`, the scopes `initval`, `self`, `prev`, `learnt_in(...)`, the options `learnt_in` and `overwrite`. An error for values from a database (`DATABASE.VARIABLE`) and for external functions. |
| `database` | command | missing |  | `test/test_preprocessor.jl` (the error) | Names MATLAB `table` and `dseries` objects for `shock_paths`; the command is not in the JSON: the error comes when a value of the block uses it. With the pinned preprocessor, an error at the command. Its Julia form is a decision for the user. |
| `stoch_simul` | command | partial | A | `test/parity/stoch_simul/test_stoch_simul.jl` (models example1, example2, caldara2012, rbc_loglinear; tolerance 1e-9). Order 1, end to end: steady state, decision rules (`ghx`, `ghu`; `dr=cycle_reduction` as `dyn_first_order_solver.m` and the 7.2 MEX since 2026-12-21: default tolerance 1e-7, residual check (error 403), iteration-limit errors 401/403, errors with `k_order_solver`, at order 3 and for a variable that is never current; `make_fixtures_cr.m`, example1, fs2000, sw2007, 78 checks), theoretical moments, variance and conditional variance decompositions, IRFs (`relative_irf`, `irf_shocks`), simulations and simulated moments with MATLAB's shocks, `hp_filter`, `one_sided_hp_filter`, `bandpass_filter`, `spectral_density`, `loglinear`. Orders 2 and 3, with MATLAB's decision rules fed in (keyword `decision_rule`): `simult_` with and without `pruning`, simulated moments, theoretical moments (mean correction at order 2; pruned state space at orders 2 and 3), generalised IRFs (MATLAB's draws replayed; Dynare.jl's own draws compared statistically, 1000 replications a side, 4 standard errors). `test/parity/unit_root_moments/test_unit_root_moments.jl` (theoretical moments of models with a unit root: McCandless (2008) ch. 9 at order 1, order 2, with `pruning`, `hp_filter`, `bandpass_filter`, variable subsets; small models with a random walk and a cointegrated variable, a root at -1, two unit roots, an I(2) variable, a complex pair on the unit circle, one state; the unit-root radius at `1 - 7.5e-7` and `1 - 2e-6` and with `qz_criterium = 1.001`; Schmitt-Grohe and Uribe (2003) model 5 from DSGE_mod; tolerance 1e-9). | Ported 2026-12-20 from matlab/stoch_simul.m, stochastic_solvers.m, simult_.m, irf.m, th_autocovariances.m, disp_th_moments.m, disp_moments.m, compute_variance_decomposition.m, conditional_variance_decomposition.m, +pruned_SS/pruned_state_space_system.m, disp_th_moments_pruned_state_space.m, UnivariateSpectralDensity.m (`src/stoch_simul.jl`, `src/stoch_simul_pruned.jl`). **Orders 2 and 3 work end to end with the two forks pinned in `Project.toml`** (QuasiTriangular, KOrderPerturbations; see Known discrepancies): the decision rules (`ghx` to `ghs2`, and at order 3 `ghxxx`, `ghxxu`, `ghxuu`, `ghuuu`, `ghxss`, `ghuss`, `g_0` to `g_3`) are within 1.3e-13 (order 2) and 7.6e-13 (order 3) of MATLAB on example1, example2 and caldara2012; `simult_` is also run with Dynare.jl's own rules at orders 2 and 3; a bare `stoch_simul;` (default order 2) runs. No `@test_broken` is left in the test. Shocks are zero-mean with zero third moments, as in MATLAB's `stoch_simul`. A sweep over the 54 comparable DSGE_mod models at orders 1 to 3 is in `test/parity/dsge_mod_sweep` (its own section below); the model's third derivatives are sparse since KOrderPerturbations 0.1.4-DEV. Results in `results.stoch_simul` (`dr` in MATLAB's `oo_.dr` layout, moments, `exo_simul`, `endo_simul`). Every option of the 7.2 manual is supported or raises an error (list in docs/src/model-file/local-approxiation.md); `dr=logarithmic_reduction`, `aim`, `qz_zero_threshold`, `solve_algo`, `partial_information`, `tex`, `simul_replic > 1` raise errors. Untested: plots, `graph_format`, the zero-Hessian fallback to order 1, `histval` with `loglinear`, simulated moments with `loglinear` (the fixture has no shocks for that case). At order 3 and with `k_order_solver` the first order is computed as by the `k_order_perturbation` MEX since 2026-12-23 (`KOrderPerturbations.korder_first_order` in the fork, on plain inputs, ported from Dynare 7.2's `mex/sources/libkorder/kord/first_order.cc`, validated against the MEX's output; `src/korder_first_order.jl` builds its inputs from `Model` and stores the result in LinearRationalExpectations' layout); MATLAB's error code 9 of a failing k-order solve is not reproduced (Dynare.jl raises the first-order solver's exceptions). MATLAB's `check_model.m` (since 2026-12-23, `src/check_model.jl`, `test/parity/covariance_checks`): stops for a negative variance of a shock or of a measurement error and for a covariance implying a correlation above 1 in absolute value, with MATLAB's messages, and warns when a variable never appears in the current period. **Unit roots (2026-12-23)**: the Lyapunov equation of the states is solved as `lyapunov_symm.m` (LinearRationalExpectations `lyapunov_symm!`: the eigenvalues of modulus above `2 - qz_criterium` are dropped, the solution is finite) and a variable is nonstationary when `abs(ghx*u) >= schur_vec_tol` (1e-11) for the unit-root Schur vectors `u`, as `th_autocovariances.m`: NaN moments for the nonstationary variables only, finite ones for the others, within 5.8e-14 of MATLAB (`test/parity/unit_root_moments`; `qz_criterium` is tested there and in `test/parity/qz_criterium`). The order-2 mean of such a model: see Known discrepancies. `noprint` (and `print`) stays in force for the commands that follow, as MATLAB's `options_.noprint` (2026-12-24, `test/parity/noprint`). |
| `extended_path` | command | ported |  | `test/parity/perfect_foresight` (x01-x30; phase 4 cases from MATLAB on the M4, shocks replayed) | Rewritten 2026-12-21 from matlab/ep/ (extended_path.m, extended_path_core.m, extended_path_initialization.m, extended_path_homotopy.m, solve_stochastic_perfect_foresight_model_0/_1.m, ep_problem_0/_1.m, setup_integration_nodes.m, get_block_world_nbr.m; `src/extended_path.jl`). Orders 0 to 3 (the stochastic extended path), full and sparse trees, tensor Gauss-Hermite, Stroud-5 and unscented integration, `number_of_quadrature_nodes`, `hybrid` (= 2), `use_first_order_solution`, start at `histval`, `lmmcp` at order 0 (LMMCP; ignored with a warning at order > 0, as MATLAB). Paths within 1.8e-14 of MATLAB on `ep_rbc.mod`, and a failing period is the period where MATLAB fails. MATLAB's `extended_path_homotopy` is ported as it is, including that on success it keeps the solution of the last step before the full shock (a warning is printed; Known discrepancies). x01 to x03 (`pf_rbc.mod`) are tested with the complex-arithmetic fallback (2026-12-22, Known discrepancies). The pinned preprocessor rejects `integration`, `tree`, `number_of_quadrature_nodes` and `hybrid = N` (12 cases `@test_broken` for the command and tested through the function with the 7.2 options). `lmmcp` at order 0: x21, 1e-9 (MATLAB's LMMCP solver since 2026-12-27). Not compared with MATLAB: `hybrid = 1`, the first loop of the homotopy. Raise an error: `varexo_det`, purely forward or purely backward models. MATLAB's quirks ported as they are: README of the test folder. |
| `occbin_constraints` | block | ported | B | `test/parity/occbin_solver` (rbc_occbin and a variant with the constraints swapped: two constraints; NKM: one) | Constraint strings compiled into a Julia `occbin_difference` (`src/occbin/constraints.jl`). `error_bind`/`error_relax` raise an error. With constraints declared, estimation (`estimation`, `mode_compute!`, `rwmh_compute!`, the MCMC) uses the OccBin piecewise Kalman filter (one constraint), and `calib_smoother` raises an error (MATLAB switches to OccBin filters). |
| `occbin_setup` | command | ported | B | `test/parity/occbin_solver` (rbc_occbin and a variant with the constraints swapped: two constraints; NKM: one) | Options ported: `simul_periods`, `simul_check_ahead_periods`, `likelihood_piecewise_kalman_filter` (the default; used by estimation), `likelihood_inversion_filter` (the IVF likelihood, `test/parity/occbin_ivf`; one constraint; missing observations, but not a period without any, as MATLAB; no measurement errors); all others (`simul_maxit`, `simul_debug`, `simul_curb_retrench`, `simul_periodic_solution`, `smoother_*`, `likelihood_*`, `filter_*`, …) raise an error naming the option as the manual does. Smoother options (2026-12-20): `smoother_periods`, `smoother_maxit`, `smoother_check_ahead_periods`, `smoother_curb_retrench`, `smoother_periodic_solution`, `smoother_debug`, `smoother_inversion_filter`, the seven that MATLAB's `+occbin/setup.m` copies; in 24 cases (8 option settings at 3 parameter points) Dynare.jl's flags and regimes equal MATLAB's and results agree within 3.4e-10, from a scratch MATLAB run that is not a committed fixture yet (the committed test checks only that each option changes the outcome). As in MATLAB, options keep their values from one `occbin_setup` to the next (before 2026-12-20 a bare `occbin_setup` reset the likelihood's filter to the PKF). MATLAB 7.2 fixtures and timing baseline for OccBin estimation (PKF, IVF): `test/parity/occbin_nkm`, `benchmark/RESULTS.md`. The OccBin smoother's plots (2026-12-23, `test/parity/occbin_smoother_plots`): see `calib_smoother`. `options_.occbin.smoother.plot = false;` (a MATLAB line in the `.mod` file, MATLAB's only way to switch them off: `smoother_plot` is ignored by setup.m and raises an error here) is supported. |
| `occbin_solver` | command | partial | B | `test/parity/occbin_solver` (rbc_occbin and a variant with the constraints swapped: two constraints; NKM: one) | Same options as `occbin_setup`. Results in `context.results.model_results[1].occbin.simul`. Untested branch: with two constraints, the first binding alone in the last binding period (see the test's README); it stays `partial` until a MATLAB case covers it. |
| `occbin_graph` | command | ported | B | `test/parity/occbin_graph` (rbc_occbin as installed, `occbin_graph;` and `(noconstant)` on rbc_occbin (two constraints) and on NKM (one constraint, 24 variables, three figures), a repeated name, a shock that is zero in most periods; 670 checks) | Ported 2026-12-22 from matlab/+occbin/graph.m, pltorg.m, varlist_indices.m, dyn_figure.m, dyn_saveas.m (`src/occbin/graph.jl`). Draws the piecewise-linear and linear paths of the last `occbin_solver` (shocks: their surprise-shock sequence, padded with zeros) with MATLAB's panel order (endogenous variables in list order, then shocks), titles, axis limits, legend, subplot grids of `pltorg.m` and figure names, and saves `<model>/graphs/<model>_occbin_<k>.png` (MATLAB: `.eps`). Option `noconstant` (deviations from the steady state; it holds for that command only, as graph.m works on a copy of `options_`). Empty list: every endogenous variable except auxiliaries. Compared with MATLAB's figure handles (`XData`/`YData`, `XLim`/`YLim`, subplot positions, titles, legends, file names): every drawn value within 2.0e-14 relative, structure exact. Results in `results.model_results[1].occbin.graphs` (one `OccbinGraphResults` per command; MATLAB stores nothing). As MATLAB, `nograph` does not stop the figures (pydynare DYNARE_BUGS.md OccBin #71, checked in MATLAB: `fixtures_nograph.csv`); the Julia function `Dynare.occbin_graph!(context; var_list, noconstant, nograph, nodisplay, graph_format)` has a `nograph` keyword that computes the figures without writing files, and takes `graph_format` (eps and fig saved as PNG, pdf, none) and `nodisplay`. The `.mod` command saves PNG and follows an earlier estimation's `nodisplay` (Dynare.jl keeps no global `options_.graph_format`, so a `graph_format` set by an earlier command is not seen; MATLAB's would be). `TeX` (the LaTeX loader file of graph.m) is not written. Not used by graph.m, so not ported: `+occbin/plot_regimes.m` and `make_chart.m` (called by no 7.2 code), `plot_irfs.m` (`occbin.irf` only); the smoother's regimes are not drawn by `occbin_graph`. Where MATLAB fails or differs, see Known discrepancies "occbin_graph". |
| `occbin_write_regimes` | command | ported | B | `test/parity/occbin_nkm/test_occbin_tools.jl` (six files equal MATLAB's line for line) | Ported from matlab/+occbin/write_regimes_to_xls.m. **Writes CSV, not XLS** (no Excel writer among the dependencies; decision pending with the user), to `<model>/output/<filename>.csv`, with MATLAB's columns and cell strings (`int2str`). Options `simul`, `smoother`, `filename`, `periods` (as the code, not the manual: a list of time labels, row k is the k-th history element; `periods=10` gives one row). Two-constraint column names are written but untested (no fixture). |
| `varobs` | command | preprocessor |  | | Used by estimation; check how it is read. |
| `observation_trends` | block | partial |  | `test/parity/trend_models` (`calib1_matlab.mod`, `calib1_matlab_2obs.mod`, unchanged from MATLAB) | Handler `observation_trends!` (2026-12-21, `src/filters/kalman/kalman.jl`): coefficients (a parameter or a number, evaluated when the block is read; MATLAB evaluates them when the smoother runs) for observed variables only, used by `calib_smoother`; the shock decompositions raise an error with trends. In `estimation` the trend index starts at 1 whatever `first_obs` (MATLAB: `first_obs + t - 1`), not compared with MATLAB. |
| `estimated_params` | block | partial |  | `test/parity/prior_bounds/test_prior_bounds.jl`, `test/parity/priors_shocks` | Every prior shape with the third and fourth prior parameters `p3`, `p4` as MATLAB 7.2 (2026-12-24, `prior_bounds`: hyperparameters, bounds, densities, draws; SW2007 and NKM log prior and log posterior, SW2007 mode). MATLAB's errors for the prior inputs, point priors and uniform priors included. `skew` lines raise an error. Bounds: used by the starting-value check, the mode search, the Hessian after it, `mode_check` and, as MATLAB's code but not its manual, the proposals of the MCMC (2026-12-24, `test_prior_trunc.jl`). |
| `estimated_params_init` | block | partial |  | `test/parity/prior_bounds` (`pb_priors.mod`) | `corr` lines (either order of the two names) since 2026-12-24 (an `UndefVarError` before). |
| `estimated_params_bounds` | block | ported |  | `test/parity/small_commands/test_small_commands.jl` (`ep_*`: bounds, log prior and posterior kernel at a point, fs2000 and SW2007) | Parameters and `stderr` lines. `corr` lines: the preprocessor (both binaries) writes an expression bound unquoted, `(-0.5)`; the JSON reader repairs it and the bound is MATLAB's (`test/test_preprocessor.jl`); bounds of a correlation are limited to [-1, 1] as in `set_prior.m` (`test/parity/prior_bounds`, `pb_priors.mod`). fs2000 with removed parameters within 3.5e-15 (fixtures at MATLAB's default `riccati_tol`, Dynare.jl's default since 2026-12-22). SW2007 within 6e-14. |
| `estimated_params_remove` | block | ported |  | `test/parity/small_commands/test_small_commands.jl` | Parameters and `stderr` lines, MATLAB's "is not estimated" error. Untested: `corr` lines. |
| `estimation` | command | partial | B | `test/parity/fs2000_likelihood` (log likelihood, log prior, steady state at fixed parameters; posterior mode of the `estimation` command on fs2000_rho005), `test/parity/particle_filters`, `test/parity/online_filter`, `test/parity/posterior_order23`, `test/parity/solvopt_gradient`, `test/parity/smc_samplers`, `test/parity/occbin_pkf_tails` | **`order = 2` and `3` (E13, 2026-12-29): the nonlinear filters `nlkf`, `gf`, `sis` (default), `apf`, `gmf`, `cpf` with every option of the manual (`src/nonlinear_filters/`); mode search, Hessian, `mode_check`, MCMC. Not supported at these orders: OccBin, `dsge_var`, `mode_compute = 11` (an error, as in MATLAB 7.2). `hssmc`, `dsmh` and `dime_mcmc` are not compared with MATLAB at these orders. No smoother (none in MATLAB).** **The posterior analyses at order 2 and 3 (`test/parity/posterior_order23`, 2026-12-29)**: `bayesian_irf` (generalised impulse responses at the order of the estimation, with or without `pruning`; `relative_irf`, `irf`, `irf_shocks`) and `moments_varendo` (with `pruning`: covariances, autocorrelations and `contemporaneous_correlation` of the pruned state space; without: MATLAB's message and no moments; the variance decompositions exist at order 1 only). `filtered_vars`, `filter_step_ahead`, `smoother` and `forecast` with an MCMC: MATLAB's error "Particle Smoothers are not yet implemented", unless `sub_draws = 0`. `filter_covariance`, `filter_decomposition`, `smoothed_state_uncertainty`, `smoother_redux`: no effect, with a message. Track B goal: estimation with OccBin (inversion filter, piecewise Kalman filter). The likelihood's Kalman filters switch to the steady-state filter as MATLAB's (`riccati_tol`, default 1e-6 since 2026-12-22; `options_.riccati_tol = <value>;` in the `.mod` file or `set_riccati_tol!` in Julia; see Known discrepancies). OccBin inversion filter (`occbin_setup(likelihood_inversion_filter)`): `Dynare.occbin_ivf_loglikelihood`, parity in `test/parity/occbin_ivf` (named points and 200 prior draws, error codes included), used by the estimation objective, newrat (no outer-product Hessian, as MATLAB; replay of MATLAB's first two iterations in `test/parity/newrat`) and the MCMC. Blanchard-Kahn failures get MATLAB's penalty `info(2)`, as with the PKF. OccBin PKF log likelihood: `Dynare.occbin_pkf_loglikelihood`, parity in `test/parity/occbin_nkm` and, with calibrated measurement errors and the periodic-solution branch, `test/parity/occbin_pkf_me`, and with missing observations, `test/parity/occbin_pkf_missing` (one constraint, with the brute-force regime guesses MATLAB needs at 22% of the NKM prior draws). Used by `estimation`, `mode_compute!` and `rwmh_compute!` when the model has OccBin constraints (`test_occbin_estimation.jl`: objectives match MATLAB at MATLAB's and Dynare.jl's end points). `mode_compute`: 5 (newrat, MATLAB's default, `test/parity/newrat`), 4 (csminwel) and 0; other values raise an error. The posterior variance after the search comes from MATLAB's `hessian.m`, ported (`test/parity/hessian`), with the Laplace approximation of the marginal density. MCMC (`mh_replic > 0`): MATLAB's random-walk Metropolis-Hastings with `mh_nblck`, `mh_jscale`, `mh_init_scale_factor`, `mh_drop`, `mh_conf_sig`, and the posterior mean, median, variance, HPD interval, deciles and modified harmonic mean (`test/parity/mcmc`: draw-for-draw replay of MATLAB's random numbers on fs2000_rho005 and NKM with OccBin; statistical comparison at MATLAB's defaults). `mcmc_jumping_covariance`: `hessian`, `prior_variance`, `identity_matrix` (a matrix from a file raises an error). As MATLAB at order 1, no MCMC with `mode_compute = 0` and no `mode_file`. `mode_file` reads MATLAB's `_mode.mat` (through MAT.jl) and Dynare.jl's saved contexts (`<model>/output/<model>.jls`), matching parameters by name as MATLAB's `check_mode_file.m` (`test/parity/mode_file`: mode, covariance and Laplace approximation from MATLAB's files, reordered, renamed and with extra parameters; starting point of a mode search from a partial file; the same on Smets and Wouters (2007) from MATLAB's own newrat `_mode.mat`, `test_mode_file_sw2007.jl`, 2026-12-22: mode exact, covariance within 4.0e-15, Laplace approximation and log posterior kernel at the mode within 3.9e-12, fixtures at MATLAB's default `riccati_tol`). `mh_init_scale` (deprecated in 7.2) raises an error; other MCMC options (`mh_tune_jscale`, `load_mh_file`, `mh_recover`, other samplers, `bayesian_irf`, `moments_varendo`, …) were not translated at that time and raised an error from the options constructor (all ported since: the later text of this row). MCMC defaults are MATLAB's: `mh_replic = 20000`, `mh_nblck = 2`, `mh_jscale = 2.38/sqrt(npar)`; all three can be set in the `.mod` file. With several Julia threads the chains run in parallel by default (same draws as serially); with one thread a message says how to start Julia with more. Options (audit of 2026-12-20, `test/test_estimation_options.jl`): supported are `datafile`, `nobs`, `first_obs`, `plot_priors`, `nograph`, `nodiagnostic` (it turns off the convergence diagnostics; a no-op until 2026-12-22), `taper_steps`, `geweke_interval`, `raftery_lewis_diagnostics`, `raftery_lewis_qrs`, `brooks_gelman_plotrows`, `graph_format` (eps, pdf, fig, none; other values raise an error), `posterior_nograph`, `no_posterior_kernel_density`, `order = 1`, `mode_compute` (0, 5), `mode_file`, `mh_replic`, `mh_nblocks`, `mh_jscale`, `mh_drop`, `mh_conf_sig`, `mh_init_scale_factor`, `mcmc_jumping_covariance`, `smoother`, `consider_all_endogenous`, `filter_step_ahead`, `smoothed_state_uncertainty`, `forecast` and `conf_sig` without an MCMC (`test/parity/forecast`: fs2000 within 3.4e-14, SW2007 within 3.2e-12; with `mh_replic > 0` they raise an error, MATLAB's forecasts per posterior draw are not ported); every other option of the manual raises "estimation: option X is not supported yet" (before, `presample`, `diffuse_filter`, `fast_kalman_filter`, `mode_check` and `conf_sig` were silently ignored, and others failed with a `MethodError`). Smoother (2026-12-20, `test/parity/smoother`; options `smoother`, `consider_all_endogenous`, `filter_step_ahead`, `smoothed_state_uncertainty`): as MATLAB, the classical smoother runs at the end of every estimation (at the mode, or at the posterior mean after an MCMC) and stores smoothed, updated, filtered and k-step ahead variables and smoothed shocks in `estimation.smoother` (fs2000 within 7e-14 of MATLAB); with `mode_compute = 0` and no mode file it runs at the initial values. OccBin smoother with the piecewise Kalman filter (`occbin.DSGE_smoother`, 2026-12-20, `test/parity/occbin_nkm/test_occbin_smoother.jl`, 177 checks): with OccBin constraints the estimation smoother is the piecewise Kalman smoother (linear smoother, realtime pass with the OccBin Kalman update `kalman_update_algo_3`, conditional smoother, iterations, fallbacks); results in `estimation.smoother` as for linear models, plus `occbin.smoother` (final, realtime and per-iteration regime histories, MATLAB's error and warning flags, the linear smoother). NKM at the mode-file point (first estimation command of `NKM.mod`): every `oo_` smoother field, `Init_State` and the realtime pass within 4e-13 of MATLAB, regimes and flags exact; at 5 other parameter points chosen from a scan of 1202 (conditional smoother converged, twice; realtime fallback with warning 322; 7-iteration loop with warning 320; error 322 with nothing stored) within 3.4e-10, regimes, flags and iteration counts exact. It runs after every OccBin estimation, as MATLAB (also after an IVF estimation without `smoother_inversion_filter`). One constraint only. Measurement errors (diagonal) and missing observations run but are not compared with MATLAB yet. Paths not reached by any fixture, so untested: periodic regimes (warning 321), a loop converging without warning, warning 323 (`fast`). IVF smoother (`occbin_setup(smoother_inversion_filter)`, 2026-12-20, same test): the states and shocks of the inversion filter, as MATLAB's `occbin.IVF_posterior` branch of `dynare_estimation_1.m`; NKM within 5e-13 of MATLAB, regime history exact. As MATLAB it stores smoothed variables and shocks only: the updated variables are NaN and there are no filtered, k-step ahead or state-uncertainty results, whatever the estimation options ask for; it is chosen by `smoother_inversion_filter` alone, whatever the likelihood's filter. `datafile` (2026-12-20, `test/test_datafile.jl`): `.csv` and `.mat` files (MAT v5 and v7.3, variables matched by name to `varobs` as `load_mat_file_data_legacy.m`), and a name without extension looked up as `makedataset.m` does; `.m`, `.xls`, `.xlsx` raise an error. NKM's `dataobsfile.mat` gives exactly the CSV run's likelihood and smoother. Options ported 2026-12-20 on Smets and Wouters (2007), the general functionality test (`test/parity/sw2007`): `presample`; `lik_init` 1 and 2 (`Harvey_scale_factor * I`; 3, 4, 5 raise an error); `prefilter = 0` (1 raises an error); `nodisplay`; `optim` for newrat (`MaxIter`, `TolFun`, `TolGstep`, `verbosity`) and csminwel (`MaxIter`, `TolFun`, `NumgradEpsilon`, `verbosity`, `InitialInverseHessian`), unknown keys give a warning as MATLAB, keys whose values are not ported an error; `mode_compute = 4` (csminwel, `test/parity/csminwel`: replays of MATLAB's recorded runs exact on a closed form, fs2000 and SW2007, MATLAB's random 'cliff' perturbation reproduced with MATLAB's Mersenne twister; free runs: fs2000 ends 2e-7 relative from MATLAB's point, SW2007 after the same 19 iterations and 841 evaluations 3.5e-6 from MATLAB's value). SW2007 results: default set-up (likelihood, prior, posterior at 3 points, Laplace approximation, smoother) within 3.2e-12 of MATLAB, original set-up (`presample=4, lik_init=2, prefilter=0`) within 2.9e-11; `stoch_simul` at order 1 (decision rules, moments, variance decomposition, IRFs) within 4.3e-12. Not with OccBin: `presample`, `lik_init = 2`. Open (under investigation 2026-12-20): newrat on SW2007 from the initial values stops at minus log posterior 1529.76 after 37 iterations where MATLAB reaches 1527.66 after 85: two local modes, and MATLAB reaches either (see "newrat on Smets and Wouters (2007)" below). `smoother_redux` (linear and OccBin PKF; ported from the redux branches of matlab/kalman/DsgeSmoother.m; a genuinely smaller state space, the other variables reconstructed; `test/parity/smoother` on fs2000, `test/parity/occbin_nkm` redux fixtures and NKM.mod's own 1e-10 check; not faster than the full smoother yet: its filter allocates, to fix in step 5). The smoother after an MCMC (`smoother` with `mh_replic > 0`; `src/estimation/posterior_smoother.jl`, ported from prior_posterior_statistics.m, prior_posterior_statistics_core.m, pm3.m, posterior_moments.m): linear models, OccBin PKF and IVF; mean, median, variance, HPD interval and deciles of smoothed, updated and filtered variables, shocks, measurement errors, initial state and OccBin regime duration and start, in `results.estimation.posterior_smoother`; as MATLAB the classical smoother doesn't run afterwards; MATLAB's own 50 draws replayed at 1e-9 (`test/parity/occbin_nkm/test_occbin_smoother_mcmc.jl`); no kernel density, and no HPD or deciles of State_uncertainty. Not yet (raise an error): the OccBin smoother with two constraints, correlated measurement errors or trends, unit roots. With OccBin (PKF), a log likelihood above 1e7 in absolute value is rejected (info 50, penalty 0.1), the fix of the user's local patch of `dsge_likelihood.m` (on by default; `options_.occbin.likelihood.trap = false;` in the `.mod` file or `set_occbin_likelihood_trap!(context, false)` gives stock 7.2; `test/parity/local_fixes`; see Known discrepancies). `mh_recover` also after an interrupted `load_mh_file` continuation and with chains that completed after the first incomplete one (the two cases of the local patch of `posterior_sampler_core.m`; `test/parity/mcmc_options/test_mcmc_options.jl`). **Graphs ported 2026-12-22** (`src/estimation/posterior_graphs.jl`, `test/parity/posterior_graphs`: Smets and Wouters (2007) with MATLAB's own MCMC draws loaded by `load_mh_file`, and a variant with the prior shapes SW2007 lacks and estimated measurement errors; every number within 1e-9 of MATLAB, the files written equal to MATLAB's in name). Ported from estimation/plot_priors.m, draw_prior_density.m, pltorg.m, PlotPosteriorDistributions.m, the density of posterior_moments.m (as GetPosteriorParametersStatistics.m calls it), kernel_density_estimate.m, mh_optimal_bandwidth.m, kalman/plot_classical_smoother_results.m, estimation/trace_plot.m, generate_trace_plots.m, mh_autocorrelation_function.m, sample_autocovariance.m. Prior densities (`plot_priors`, default 1): MATLAB's grid of 200 points and the densities of every shape (beta, gamma, normal with its `p3`/`p4` bounds, inverse gammas 1 and 2 also with an infinite variance, uniform, Weibull also shifted; the `NaN` above 10 where the density peaks at an end of the grid) within 1.4e-13; nine panels a figure in MATLAB's order of the parameters (`Priors_<k>`); results `Dynare.prior_density_results`. `plot_priors(; context, n_points = 200, formats)` keeps its name (exported); its grid was 100 points of Distributions' default plot before. Posterior densities after an MCMC (MATLAB's `oo_.posterior_density`, always; `oo_.prior_density` only when the graphs are drawn, as MATLAB): 512 points, rule-of-thumb bandwidth corrected for repeated draws, gaussian kernel, the circular convolution computed directly (no FFT); within 2.7e-14, bandwidths within 1.7e-16; figures `PriorsAndPosteriors_<k>` with MATLAB's mode line (`oo_.posterior_mode`: the mode of the search or of the mode file, otherwise the draw with the largest posterior kernel); results `Dynare.posterior_density_results`. `kernel_density_estimate` and `mh_optimal_bandwidth` with all seven kernels and the plug-in bandwidth (`-1`) checked on MATLAB's draws. The graphs of the classical smoother at the end of the estimation (save_display_classical_smoother_results.m: after a mode search or a mode file, or after an MCMC without `smoother`; none when the smoother runs at the initial values with `mode_compute = 0` and no mode file, as MATLAB): `SmoothedShocks_<k>`, `SmoothedObservationErrors_<k>` (only with estimated standard deviations of measurement errors, the errors above `ME_plot_tol = 1e-6`), `HistoricalAndSmoothedVariables_<k>` (yf and the data before `prefilter` demeans them); series within 3.9e-13 of MATLAB on SW2007 and on the variant with measurement errors; results `Dynare.smoother_graph_results`. Trace plots and autocorrelations: `Dynare.trace_plot(type, blck, names...)`, `Dynare.generate_trace_plots(chain_number)`, `Dynare.mh_autocorrelation_function(type, blck, names...)` and, in a `.mod` file, MATLAB's statements `trace_plot(options_,M_,estim_params_,...)`, `generate_trace_plots(...)`, `mh_autocorrelation_function(...)`, `options_.trace_plot_ma = N;`, `options_.mh_autocorrelation_function_size = N;` (native statements of the preprocessor's JSON: none of them is a preprocessor command, with the pinned build or the stock 7.2 binary). Draws, moving averages and autocorrelations within 3e-15; file names as MATLAB's (`TracePlot_<name>_blck_<chains>`, `MH_Autocorrelation_<name>`); `nograph` doesn't apply to them, as in MATLAB. Results `Dynare.trace_plot_results`, `Dynare.mh_autocorrelation_results`. Options: `nograph` (no figure; the numbers still computed), `nodisplay`, `plot_priors`, `graph_format` (eps and fig saved as PNG, pdf as PDF, none: no file; several formats), `posterior_nograph` and `posterior_graph` (they govern the graphs of `bayesian_irf` and of the posterior smoother and forecasts, as MATLAB), `no_posterior_kernel_density` (accepted: it switches off the densities of the posterior IRFs, moments and smoothed objects, which Dynare.jl doesn't compute; the densities of the parameters don't depend on it, as in MATLAB). The files left by `nograph`, `nodisplay`, `posterior_nograph`, `plot_priors = 0`, `graph_format = pdf`, `(eps, pdf)` and `none` equal MATLAB's. `tex` still raises "estimation: option tex is not supported yet" (no LaTeX output). Before, the estimation command drew Distributions' prior plots with the global context, and after an MCMC a kernel density of KernelDensity.jl with `display` only. **Posterior IRF, posterior smoother and forecast graphs (2026-12-22, `src/estimation/posterior_graphs2.jl`, `test/parity/posterior_graphs2`)**, ported from estimation/PosteriorIRF.m (graph part), PosteriorIRF_core2.m, pm3.m, pm3_core.m, prior_posterior_statistics.m (the pm3 calls), +forecasts/graph.m: each graph is described by a `Dynare.GraphFigure` (MATLAB's figure name, subplot grid, panels with position, title, lines and areas, the limits MATLAB sets) and drawn with Plots.jl. `bayesian_irf` (unless `nograph` or `posterior_nograph`): per shock the variables whose posterior mean response reaches `irf_plot_threshold` (MATLAB loops over all shocks: those outside `irf_shocks` have zero responses), nine panels on 3 × 3, the HPD band (`mh_conf_sig`; two areas from `min(HPDinf)`, none when the HPD bounds are NaN) and the mean, `axis tight`; names "Orthogonalized shock to <shock>" / "Relative response to orthogonalized shock to <shock>" (`relative_irf`); files `Bayesian_IRF_<shock>_<k>` (`Dynare.posterior_irf_graph_results`). After an MCMC with `smoother`, `filtered_vars`/`filter_step_ahead` or `forecast` (unless `nograph` or `posterior_nograph`): pm3.m's figures in MATLAB's order — `SmoothedVariables`, `SmoothedShocks`, `Constant` (the steady state of each draw), `Trend` (zero, observed variables only), `UpdatedVariables`, `SmoothedMeasurementErrors`, `Occbin_Regime`, `Occbin_Realtime_Regime` (2 × 2), `FilteredVariables`, `MeanForecast`, `PointForecast`, `PointForecastME` — the nine deciles and the mean of each variable of the list, files `<name3>_<last variable of the figure>` as MATLAB's (`Dynare.posterior_smoother_graph_results`). The posterior smoother now also stores MATLAB's `oo_.Constant` and `oo_.Trend` (`posterior_smoother.constant`, `.trend`). The `forecast` option without MCMC draws +forecasts/graph.m's figures (below, `forecast` row) unless `nograph`, in the estimation's `graph_format`. Parity on Smets and Wouters (2007) (first 100 observations, MATLAB's own 2 × 60 MCMC draws loaded, its sub-draws and forecast shocks replayed): every curve, band, base value and set limit within 2.0e-11 of MATLAB (IRFs 7.4e-14 with `mh_conf_sig = 0.8`; `relative_irf, irf_shocks, irf_plot_threshold = 0.5` and no band at 8 draws 3.4e-13 — the threshold left out only the zero responses (`yf` to `em`), so a threshold that cuts a non-zero response is not compared; pm3 2.0e-11), figure names, file names, grids, panel positions, titles, colours, line styles and widths equal; the files of the default run and of `nograph`, `posterior_nograph`, `posterior_graph`, `nodisplay`, `graph_format = pdf` and after `stoch_simul(nograph)` (none) equal to MATLAB's. Not compared with MATLAB: the OccBin regime figures, the measurement-error figures after an MCMC (SmoothedMeasurementErrors, PointForecastME), a forecast horizon of 1. `forecast` without an MCMC with the diffuse filter and OccBin constraints: 2026-12-24, 11 runs in `test/parity/occbin_filter_options/test_occbin_filter_leftovers.jl` (MATLAB's linear forecast from the last smoothed values). **MCMC convergence diagnostics** (2026-12-22, `test/parity/mcmc_diagnostics`, `src/estimation/mcmc_diagnostics.jl`; ported from `convergence_diagnostics/mcmc_diagnostics.m`, `mcmc_diagnostics_core.m`, `mcmc_ifac.m`, `geweke_moments.m`, `geweke_chi2_test.m`, `raftery_lewis.m`): after every MCMC (`mh_replic > 0` or `load_mh_file`) unless `nodiagnostic`, as `dynare_estimation_1.m`: inefficiency factors per chain on the kept draws (always); with more than 2000 draws per chain (MATLAB's warning otherwise) Geweke's diagnostics per chain (`taper_steps`, `geweke_interval`), Raftery and Lewis's with `raftery_lewis_diagnostics` (`raftery_lewis_qrs`), and with several chains Brooks and Gelman's (univariate per parameter and multivariate on the log posterior kernel), with MATLAB's tables and the figures `<model>/graphs/<model>_udiag<k>` (`brooks_gelman_plotrows` parameters each) and `<model>_mdiag` (`graph_format`; eps saved as png). Results in `results.estimation.convergence` (`Dynare.mcmc_diagnostics_results`), parameters in MATLAB's order and names. Computed by Dynare.jl from MATLAB's own draws (its `metropolis` files) on Smets and Wouters (2007): 2 chains × 2100 draws with MATLAB's defaults and two variants of the options (`mh_drop = 0`, other taper steps, interval and `qrs`; invalid `geweke_interval` and `raftery_lewis_qrs`, replaced by MATLAB's defaults), 1 chain × 2100 draws in three files, 2 chains × 300 draws; every number within 8.8e-11 of MATLAB (Raftery and Lewis exact), also through the `estimation` command (`load_mh_file, mh_replic = 0` on MATLAB's files); smoke tests of the figures, `nograph`, `graph_format` and `nodiagnostic`. Not available: `TeX` (still an error), MATLAB's `MaxNumberOfBytes` (the Raftery and Lewis file split uses MATLAB's default). Still `partial`: phase 1 step 3 adds options. `loglinear`, used by some `test/models` files that the tests don't run, now raises an error (it was silently ignored, which changes results). **Options ported 2026-12-21** (`test/parity/estimation_options2`, fs2000 and SW2007 at fixed points, full Kalman filter): `prefilter = 1` (data demeaned after the log; MATLAB's error when the steady state of the observed variables is not zero; the observed variables get the data mean as constant, k-step values only where a forecast exists); `loglinear` and `logdata` (rescaled first-order solution and its variance, data in logs, constant `log(ys)`; `Init_State_Vector` adds `ys` in levels, as MATLAB; `smoother2histval` takes exp()); `filtered_vars`, `filter_covariance`, `filter_decomposition` (`results.estimation.smoother_info`); `mode_check` with `mode_check_neighbourhood_size`, `mode_check_symmetric_plots`, `mode_check_number_of_points` (`results.estimation.mode_check`, plots `graphs/CheckPlots_k.png`, smoke test only). Smoother and likelihood within 1.2e-11 of MATLAB, mode_check within 9.1e-11 with exact point counts, except where MATLAB's own value is not determined (`alp = 0.68` and `0.74` and `mst = -1.19`: checked with the measured-noise criterion, Known discrepancies and Decisions; `alp = 0.74` is `@test_broken` with Julia 1.10 on x86_64). Raise an error: `loglinear` or `prefilter` with `forecast` or with the smoother after an MCMC; `loglinear` with OccBin (`prefilter` with OccBin: MATLAB's error); `filter_covariance` or `filter_decomposition` with OccBin, `smoother_redux` or after an MCMC; any estimation of a model with deterministic or observation trends. `mode_check_neighbourhood_size = Inf` in a `.mod` file works since 2026-12-22 (the preprocessor writes a bare `Inf`, not valid JSON, which the JSON reader repairs; `fs_mc_inf` is compared with MATLAB from the `.mod`). After an estimation with `loglinear` or `prefilter = 1`, `forecast`, `conditional_forecast`, `calib_smoother` and the shock decompositions raise an error. Untested: a mode search, an MCMC or `smoother_redux` with `loglinear` or `prefilter`; measurement errors and missing observations with them. **MCMC options ported 2026-12-21** (`test/parity/mcmc_options`, replays of MATLAB's random numbers on fs2000 and, since 2026-12-22, on Smets and Wouters (2007), `test_mcmc_options_sw2007.jl`: short chains from MATLAB's newrat mode at MATLAB's default `riccati_tol`; tuning (converging, and stopped at `maxiter`) and the `load_mh_file` continuation draw for draw (draws within 1.8e-16, log posteriors within 1.1e-10), posterior IRFs within 1.2e-12, theoretical moments within 1.1e-11, forecasts within 1.5e-12, smoothed means within 2.9e-14; binary fixtures `<case>.f64` with an index in `<case>.csv`, as `test/parity/newrat_sw2007`): `mh_tune_jscale` and `mh_tune_guess` (MATLAB's tuning path exactly); `load_mh_file` (Dynare.jl's own files in `<model>/metropolis`, which every MCMC now writes with each chain's random stream, or MATLAB's `.mat` files); `mh_recover` (Dynare.jl's files only: a recovered run equals the uninterrupted one bit for bit); `sub_draws` and `posterior_max_subsample_draws` (MATLAB's choice of draws: with several chains the smoother and the forecasts after an MCMC use a random sample with replacement, from Julia's global generator); `bayesian_irf` with `irf`, `relative_irf`, `irf_shocks` (`oo_.PosteriorIRF.dsge`, within 6.2e-12; `Dynare.posterior_irf_results`); `moments_varendo` with `ar`, `conditional_variance_decomposition`, `contemporaneous_correlation` (`oo_.PosteriorTheoreticalMoments.dsge`, within 1.2e-12; `Dynare.posterior_moments_results`); `forecast` after an MCMC (`MeanForecast`, `PointForecast`, within 1.1e-13). **Kalman filter options wired** (`kalman_algo` 0 to 4, `diffuse_filter`, `lik_init = 3`, `use_univariate_filters_if_singularity_is_detected`, `kalman_tol`, `diffuse_kalman_tol`; `test/parity/likelihood_filters`): with `lik_init = 3` the smoother, forecasts, filtered variables and `moments_varendo` raise an error before the mode search; not with OccBin. Still raise an error: `load_results_after_load_mh`, `mh_posterior_mode_estimation`, `moments_varendo` with measurement errors, `mh_recover` of a MATLAB run, the new options with OccBin where MATLAB computes something. Untested: `nodecomposition`, `PointForecastME`, the modified harmonic mean on SW2007 (NaN or Inf in MATLAB with the short chains of the SW2007 fixtures, and the same in Dynare.jl; a finite value is checked on fs2000). Not carried over to SW2007 from the fs2000 cases: the scale-0 tuning case, `mh_tune_jscale` through the `.mod` file (MATLAB's default `maxiter` is too slow there), the Kalman-filter-options test set, a binding `posterior_max_subsample_draws`, the MCMC from a MATLAB mode file and the negative-Hessian case. **The smoother with the diffuse filter** (2026-12-21, `test/parity/estimation_options3`): with `lik_init = 3`, `diffuse_filter` or `kalman_algo` 3 and 4 the estimation smoother runs MATLAB's diffuse smoother (compute_Pinf_Pstar; KalmanFilterTools' diffuse smoother with univariate steps where `Finf` is singular, whose results equal MATLAB's H1_Z and H3_Z) and stores smoothed, updated and filtered variables, k-step-ahead forecasts, shocks, measurement errors, steady state, constant and trend coefficients: within 7e-14 of MATLAB on the trend model of `trend_models` (observation trends, a unit root, one and two observed variables) and on fs2000. Models with trends are estimated with the diffuse filter only (an error otherwise). Not available there: the smoothed initial state (NaN, `@test_broken`), variances and decompositions. Raise an error with the diffuse filter: `filter_covariance`, `filter_decomposition`, `smoothed_state_uncertainty`, `smoother_redux`, `loglinear`, `prefilter = 1`, `forecast`, `moments_varendo`, the smoother after an MCMC. Untested there: measurement errors, missing observations. After an MCMC without the `smoother` option the classical smoother (the diffuse one too) runs at the posterior mean, as MATLAB with its default `frequentist_smoother = true` (dynare_estimation_1.m lines 596-609); `frequentist_smoother = false` turns that smoother off (checked without a MATLAB fixture, and through the function: the pinned preprocessor rejects the option). The OccBin smoother's plots (2026-12-23, `test/parity/occbin_smoother_plots`): the classical OccBin smoother of the estimation draws "OccBin smoothed shocks" as MATLAB (mode_compute = 0 without a mode file; after a mode search or a mode file; after an MCMC without `smoother`, at the posterior mean), with the estimation's `nodisplay` and `graph_format`, whatever `nograph`; not the posterior smoother after an MCMC with `smoother` (MATLAB's prior_posterior_statistics_core.m sets `plot = false`), not the IVF smoother. Within 4.6e-13 of MATLAB at the mode-file point and the initial values; the MCMC cases on their files. The definiteness checks of `Sigma_e` and `H` (`check_bounds_and_definiteness_estimation.m`, info 43/44/71/72, since 2026-12-23, `test/parity/covariance_checks`): in the linear likelihood and both OccBin likelihoods (PKF, IVF), after the parameters are set; the mode search's objective returns MATLAB's code and penalty, the MCMC's posterior density `-Inf`, and `estimation` stops at an initial point that fails them with MATLAB's message. Initial checks (2026-12-23, `test/parity/initial_estimation_checks`, `src/estimation/initial_estimation_checks.jl`): the checks of `initial_estimation_checks.m` for the features Dynare.jl has, with MATLAB's messages and order: number of shocks against observed variables (sample and first period, `no_init_estimation_check_first_obs` supported), shocks with zero variance, OccBin with `prefilter`, `kalman_algo` 2 or 4 (PKF), `fast_kalman_filter`, `bayesian_irf`, `moments_varendo`, the inversion filter's messages, `mh_nblocks`, `mh_drop`, the warnings on priors, on a `steady_state_model` block that changes an estimated parameter and on parameters without a value; the first evaluation of the likelihood never switches to the univariate filter (a singular model stops the command, as in MATLAB). Complex likelihood: info 46 (linear filter, OccBin PKF), 300 (IVF). KalmanFilterTools fork `bd594a3`, pinned in `[sources]`. Option `prior_trunc` (2026-12-24, `test/parity/prior_bounds/test_prior_trunc.jl`): default 0, as MATLAB; it stays in force for later `estimation` commands. Without an initial value the search starts from the declared prior mean, bit for bit as MATLAB (2026-12-24, `test/parity/prior_bounds/test_declared_moments.jl`). Diffuse smoother in periods with `Finf = 0` and the smoothed state in period 0: `test_smoother_diffuse.jl` (3 of its cases, 2026-12-24). OccBin: `presample`, `lik_init` 1 to 3, `diffuse_filter` and `kalman_algo` (0, 1, 3 with the piecewise Kalman filter; every value 0 to 4 with the inversion filter) as MATLAB, in both likelihoods and in the smoother after the estimation (2026-12-24, `test/parity/occbin_filter_options`: NKM and NKM with a unit root, `src/occbin/diffuse.jl`). `lik_init` 4 and 5: ported 2026-12-24 (`test/parity/lik_init45`: linear likelihood, smoothers, OccBin; reference from the Mac Pro, where Dynare's Riccati solver runs; Known discrepancies, "`lik_init` 4 and 5"). `forecast` after an MCMC with OccBin constraints: since 2026-12-25 (`test/parity/occbin_forecast_mcmc`), per posterior draw the piecewise-linear simulation from the last smoothed state (PKF or inversion filter), without shocks (`mean_forecast`), with one draw of shocks (`point_forecast`) and with measurement errors (`point_forecast_me`); reference: Dynare 7.2 with three bugs corrected (Known discrepancies, "Forecasts per posterior draw with OccBin"). 2026-12-27: `mode_compute = 9` (CMA-ES, `src/estimation/cmaes.jl`, `test/parity/cmaes`, `test/parity/cmaes_commands`: Smets and Wouters with 4 and 5 parameters and a short NKM search with the PKF, MATLAB's draws replayed), within the prior's bounds with `prior_trunc`; the Hessian afterwards is `hessian.m`'s. 2026-12-27: `mode_compute = 8` (Dynare's simplex, `src/estimation/simplex.jl`, `test/parity/simplex`: Smets and Wouters with 4, 5 and 36 parameters and NKM with the PKF end at MATLAB's mode); the Hessian afterwards is `hessian.m`'s, as after csminwel. 2026-12-28: `mode_compute = 2` (simulated annealing, `test/parity/simulated_annealing`) and `101` (SolvOpt, `test/parity/solvopt`): with them every optimizer of Dynare's own code is ported (0, 2, 4, 5, 8, 9, 101). 2026-12-28: `heteroskedastic_filter` (`test/parity/heteroskedastic`), also with the OccBin PKF. `posterior_sampling_method` and `posterior_sampler_options` (2026-12-28, `test/parity/slice_sampler`): the random-walk Metropolis-Hastings with all its options (`proposal_distribution` with the Student proposal, `student_degrees_of_freedom`, `use_mh_covariance_matrix`, `scale_file`, `save_tmp_file`) and the slice sampler (`rotated`, `mode_files`, `slice_initialize_with_mode`, `initial_step_size`, `use_mh_covariance_matrix`, `use_prior_draws`, `save_tmp_file`, `save_iter_info_file`, `fast_likelihood_evaluation_for_rejection`), with the linear likelihoods and OccBin's. One chain, or several with uniform priors, are MATLAB's draw for draw (linear likelihoods and the piecewise Kalman filter); with other priors the starting points of several chains differ (MATLAB draws them with `randn`, `gamrnd` and `betarnd`). Errors that name them: the samplers `tailored_random_block_metropolis_hastings`, `independent_metropolis_hastings`; the slice options `mode`, `maximize`, `maximize_using_mh_bounds`, `mode_compute`, `draw_init_state_from_smoother`, `draw_init_state_with_rotated_slice`. The online filter, `posterior_sampling_method = 'online'` (2026-12-29, `test/parity/online_filter`, orders 1 to 3), with `posterior_sampler_options` `particles`, `liu_west_delta`, `liu_west_max_resampling_tries`, `second_resampling`. `posterior_sampling_method = 'hssmc'`, `'dsmh'` and `'dime_mcmc'` (2026-12-29, `test/parity/smc_samplers`; `mh_posterior_mode_estimation` with `dime_mcmc` is an error). **`analytic_derivation`** (2026-12-28, `test/parity/analytic_derivation`): csminwel and newrat with the analytic gradient (newrat with the outer product of the gradients), the analytic Hessian after any mode search. `analytic_derivation` with `mode_compute = 101` (SolvOpt) since 2026-12-29 (`test/parity/solvopt_gradient`). An error with `lik_init` 4 and 5, missing observations with the multivariate filter, OccBin constraints and what MATLAB excludes (`loglinear`, the diffuse filter, `heteroskedastic_filter`). **`dsge_var`, `dsge_varlag`** (2026-12-28, `test/parity/dsge_var`): DSGE-VAR with a calibrated weight (also `inf`) or an estimated one (`dsge_prior_weight`), any number of lags, `prefilter`, `loglinear`, a `data` command; the mode searches, the Hessian, the Laplace approximation, the MCMC with its analyses and the posterior IRFs of the VAR with their graphs. Errors of Dynare.jl only with `dsge_var`: OccBin constraints, `heteroskedastic_filter`, `analytic_derivation`, `bayesian_irf` with `dsge_var = inf` or `dsge_varlag = 0`, a model with unit roots with `lik_init` other than 1. **More options** (E12, 2026-12-28, `test/parity/estimation_options4`: Smets and Wouters and the NKM with its constraint, 1e-9): `additional_optimizer_steps`, `silent_optimizer`, `cova_compute`, `huge_number`, `dirname`, `selected_variables_only`, `consider_only_observed`, `consider_all_endogenous_and_auxiliary`, `mh_initialize_from_previous_mcmc` (`_directory`, `_record`, `_prior`), `load_results_after_load_mh`, `mh_posterior_mode_estimation`, `endogenous_prior`, `nobs = [a:b]` (recursive estimation) and `first_obs = [a:b]` (rolling window), `datafile` with a `.m` file of assignments of numbers, `optim = ('NumgradAlgorithm', 3 | 5 | 13 | 15)`. Accessors: `estimation_optimization_info`, `recursive_estimation_results`. Still refused (as of that batch; `order > 1` and the particle filters are ported since, E13): the skewed Kalman filter, `conditional_likelihood`, `fast_kalman_filter`, `xls_sheet`/`xls_range`, `lyapunov`, `tex`, the optimizers 1, 3, 6, 7, 10 to 13 and 102 and user-defined ones. |
| `data` | command | ported | | `test/parity/data_command` (SW2007 and NKM: sample, log likelihood within 1e-9, decompositions; options and errors) | `file` (.csv, .mat, .m in dseries' form), `first_obs`, `last_obs` (dates; 1Y, 2Y, ... for a file without dates), `nobs`. Read by `estimation`, `calib_smoother` and the shock decompositions, whose own `first_obs` and `nobs` don't change the sample (a warning; MATLAB is silent). Raise an error: `series` (a MATLAB `dseries` object: its Julia form is a decision of the user), `xls_sheet`, `xls_range`, a `datafile` option of this or an earlier command (as MATLAB), `estimation`'s `first_obs` with trends or `heteroskedastic_filter`. (2026-12-28) |
| `filter_initial_state` | block | partial |  | `test/parity/calib_smoother` (`fs_cs_initstate`) | For `calib_smoother` and the shock decompositions. `estimation` raises an error; not supported with OccBin or `smoother_redux`. |
| `bvar_density` | command | ported |  | `test/parity/bvar` (log marginal density, prior and posterior at 1e-9) | 2026-12-28. From matlab/+bvar/density.m and toolbox.m (`src/bvar.jl`). An improper prior gives NaN with a message (Known discrepancies, "BVAR"). |
| `bvar_irf` | command | ported |  | `test/parity/bvar` (on MATLAB's draws, 1e-9) | 2026-12-28. From matlab/+bvar/irf.m. MATLAB's responses after the first period are not those of the VAR: reproduced (Known discrepancies, "BVAR"). |
| `matched_moments` | block | ported |  | `test/parity/gmm_smm/test_gmm_smm.jl` | Duplicates dropped as MATLAB; a second block replaces the first (as MATLAB's driver). |
| `matched_irfs` | block | ported |  | `test/parity/irf_matching/test_irf_matching.jl` | Values and weights, `overwrite`, several blocks (`src/mom/matched_irfs.jl`). An expression in parentheses is evaluated as Julia code (a vector defined on a line of the `.mod` file works; MATLAB indexing `x(1:3)` and anonymous functions don't). |
| `matched_irfs_weights` | block | ported |  | `test/parity/irf_matching/test_irf_matching.jl` | 2026-12-28. |
| `method_of_moments` | command | partial |  | `test/parity/irf_matching/test_irf_matching.jl`, `test/parity/gmm_smm/test_gmm_smm.jl`, `test/parity/mom_analytic/test_mom_analytic.jl`, `test/parity/mom_analytic23/test_mom_analytic23.jl`, `test/parity/solvopt_gradient` | **Since 2026-12-29 (E11): `analytic_standard_errors` and `analytic_jacobian` (the gradient goes to csminwel and SolvOpt) at orders 1 to 3, and `dirname` for GMM, SMM and IRF matching.** **`mom_method = GMM`** (orders 1 to 3, pruned) **and `SMM`** (orders 1 to 3, with or without pruning, measurement errors, filters), 2026-12-28: `weighting_matrix` (`DIAGONAL`, `OPTIMAL`, `IDENTITY_MATRIX`, a `.mat` file) in stages, `weighting_matrix_scaling_factor`, `bartlett_kernel_lag`, `penalized_estimator`, `prefilter`, `first_obs`, `nobs`, missing data, optimizers 0, 2, 4, 5, 8, 9, 101, `mode_file`, `mode_check`, `verbose`, standard errors by finite differences (`se_tolx`), J test, table; results in a `MomentsResults`. Errors: `mode_compute = 13` (lsqnonlin, MATLAB's default with the Optimization Toolbox: `mode_compute` must be given), 1, 3, 6, 7, 10, 12, 102, order 4 and above, `mh_replic > 0` with priors, `xls_*`, `tex`, `lyapunov_doubling_tol` and `lyapunov_complex_threshold` other than the default for GMM at orders 2 and 3. No effect in MATLAB either (a message): `logdata`, `lyapunov`, `cova_compute`, the options of IRF matching and of the MCMC, those of SMM with GMM. **`mom_method = irf_matching`** at orders 1 and 2, with or without priors: mode search (`mode_compute` and `additional_optimizer_steps` 0, 2, 4, 5, 8, 9, 101), `mode_file`, `mode_check`, `verbose`, Hessian, standard errors, Laplace approximation, random-walk MCMC with `mh_tune_jscale`, diagnostics and modified harmonic mean, the table and the graphs. Results: `Dynare.method_of_moments_results()`. Errors (IRF matching): `irf_matching_file`, order 3 and `k_order_solver` (MATLAB stops too), `tex`, `load_mh_file`, `mh_recover`, `load_results_after_load_mh`, `mh_initialize_from_previous_mcmc*`, `mh_posterior_mode_estimation`, other samplers, `posterior_sampler_options`, `qz_zero_threshold`, optimizers 1, 3, 6, 7, 10, 12, 102. No effect in MATLAB either (a message): `lyapunov*`, `schur_vec_tol`, `posterior_max_subsample_draws`, `no_posterior_kernel_density`. |
| `model_comparison` | command | ported |  | `test/parity/model_comparison` (31 cases on MATLAB's densities, 1e-9, and the printed text; SW2007 with four parameters against a restricted version, and NKM with the PKF against linear NKM, estimated by Dynare.jl at MATLAB's modes, 1e-9; three models with Dynare.jl's own modes, 1e-2) | From matlab/estimation/model_comparison.m (`src/estimation/model_comparison.jl`, `model_comparison!`). Results in `context.workspaces[:model_comparison]` (`ModelComparisonResults`; `r["m1"].Posterior_Model_Probability`). The densities of the other models come from `<model>/output/<model>.jls` (Dynare.jl) or, if there is none, `<model>/Output/<model>_results.mat` (MATLAB). `marginal_density` holds for the later `model_comparison` commands of the file, as in MATLAB. Not ported: the LaTeX table (no `tex` option in Dynare.jl). |
| `shock_decomposition` | command | ported |  | `test/parity/shock_decomposition/test_shock_decomposition.jl` (17 MATLAB runs, fs2000 and SW2007), `test/parity/sw2007/test_sw2007.jl` | Ported 2026-12-20 from matlab/shock_decomposition/shock_decomposition.m (`src/shock_decomposition.jl`); results in `results.estimation.shock_decomposition`, accessor `Dynare.shock_decomposition(var)`. Tested: `parameter_set`, `datafile`, `first_obs`, `nobs`, `init_state`, `use_shock_groups`, `nograph`, the `prefilter` error. `with_epilogue` raises an error (the preprocessor's JSON has no epilogue block; `fs_sd_epilogue` is `@test_broken`); `loglinear`, `diffuse_filter`, `diffuse_kalman_tol`, `xls_sheet`, `xls_range` raise errors; the pinned preprocessor rejects `kalman_algo`, `kalman_tol`, `forecast_type` and `use_shock_groups=default` here. Graphs through the smoother (2026-12-23, `test/parity/shock_decomposition_graphs`): as MATLAB (shock_decomposition.m sets `options_.nograph = true`, `plot_priors = 0` before evaluate_smoother.m) no prior densities and no smoother graphs; with OccBin, the OccBin smoother's figures "OccBin smoothed shocks" (whatever `nograph`), compared value by value (NKM: within 6.0e-13). SW2007: the graph files other than the decomposition's own charts equal MATLAB's (prior_mean without `nograph`, calibration, after an estimation). |
| `shock_groups` | block | ported |  | `test/parity/shock_decomposition/test_shock_decomposition.jl` (3 runs) | Grouping as plot_shock_decomposition.m's `make_the_groups`. |
| `realtime_shock_decomposition` | command | ported |  | `test/parity/shock_decomposition/test_shock_decomposition.jl` (6 runs: pools, `time_<j>` vintages, conditional and forecast decompositions, `fast_realtime`) | From matlab/shock_decomposition/realtime_shock_decomposition.m. The default `presample` is 1, as MATLAB's code. Graphs through the smoother (2026-12-23, `test/parity/shock_decomposition_graphs`): none (as MATLAB: `nograph` and `plot_priors = 0` forced); with OccBin, one set of "OccBin smoothed shocks" figures per vintage's smoother run, all saved over the same file as MATLAB (NKM, 120 observations: the 119 figures compared, within 6.0e-13). |
| `plot_shock_decomposition` | command | partial |  | `test/parity/shock_decomposition/test_shock_decomposition.jl` (selection and arithmetic on `fs_rt`, against the stored arrays, not against MATLAB) | `realtime` 0-3, `vintage`, groups, `diff`, `type` qoq/yoy, `flip`, `fig_name`, `graph_format`, `nodisplay`, `nograph`; stacked bars with the smoothed line. Raise an error: `type=aoa`, `steadystate`, `detail_plot`, `init2shocks`, `write_xls`, `plot_init_date`, `plot_end_date`, `max_nrows`, `colormap`. No MATLAB fixture covers the graphs. |
| `init2shocks` | block | ported | | `test/parity/init2shocks` (`ls2003_plot.mod` and SW2007: the plotted values within 1e-9) | Named blocks; used by `plot_shock_decomposition(init2shocks[=NAME])`. (2026-12-28) |
| `initial_condition_decomposition` | command | ported |  | `test/parity/shock_decomposition/test_shock_decomposition.jl` (2 runs) | From matlab/shock_decomposition/initial_condition_decomposition.m. It always plots, as MATLAB (`nodisplay` saves without showing). Graphs through the smoother (2026-12-23, `test/parity/shock_decomposition_graphs`): none (as MATLAB); with OccBin the OccBin smoother's figures, with MATLAB's `options_.nodisplay` (not the command's own `nodisplay`, which is `plot_shock_decomp.nodisplay`), within 4.0e-13. |
| `squeeze_shock_decomposition` | command | ported |  | `test/parity/shock_decomposition/test_shock_decomposition.jl` (3 runs) |  |
| `calib_smoother` | command | ported |  | `test/parity/calib_smoother/test_calib_smoother.jl` (19 MATLAB runs: fs2000, SW2007, NKM with the OccBin PKF, IVF and without `occbin_setup`; smoothed, updated and filtered variables, k-step-ahead forecasts and variances, shocks, OccBin regimes) | Ported 2026-12-20 from matlab/kalman/evaluate_smoother.m, DsgeSmoother.m, store_smoother_results.m, missing_DiffuseKalmanSmootherH1_Z.m (filter covariances and decomposition) and estimation/dynare_estimation_init.m (`src/calib_smoother.jl`; it reuses the estimation smoothers). Smoothed shocks are dated as MATLAB (they were one period early). A model with `occbin_constraints` runs the OccBin smoother, with or without `occbin_setup`, as MATLAB. Tested: `datafile`, `first_obs`, `nobs`, `parameter_set` (calibration, prior_mean, prior_mode), `filtered_vars`, `filter_step_ahead`, `filter_covariance`, `filter_decomposition`, `smoother_redux`, `kalman_algo` 2-4, the `prefilter` error, the `filter_initial_state` block. A forecast error variance that is not positive definite (a negative calibrated variance, an indefinite `Sigma_e` or `H`), with measurement errors, missing observations and `kalman_algo = 2`: ported 2026-12-24, `test/parity/covariance_checks/test_smoother_indefinite.jl` (67 cases on small models, 28 on NKM with OccBin). Untested: the posterior parameter sets. Raise an error: `loglinear`, `diffuse_kalman_tol`, `heteroskedastic_filter`, `xls_sheet`, `xls_range`, `kalman_tol`, `mle_mode`; `filter_covariance`, `filter_decomposition` and `filter_initial_state` with OccBin or `smoother_redux`. Models with deterministic trends or unit roots, and the `diffuse_filter` option (2026-12-21): DsgeSmoother's diffuse initialisation (matlab/estimation/compute_Pinf_Pstar.m ported, `lik_init = 3`), observation trends removed as compute_trend_coefficients.m (`g*(first_obs+t-1)`), KalmanFilterTools' diffuse smoother (`trend_calibsmoother!`); `test/parity/trend_models` (a model with a stochastic trend with drift): smoothed and updated variables and shocks within 4.1e-14 of MATLAB, with one observed variable and with two (more observed variables than unit roots: MATLAB's univariate diffuse smoother; needs the KalmanFilterTools fork at `diffuse-univariate-smoother`, Known discrepancies). MATLAB's own `calib1_matlab.mod` (with `observation_trends`) runs unchanged. Only `datafile`, `first_obs`, `nobs` and `diffuse_filter` are supported on that path. Unlike MATLAB, a unit root without `diffuse_filter` runs (MATLAB stops with a Blanchard-Kahn error). Most of `compute_Pinf_Pstar` (the Lyapunov recursion over the stable block) is exercised by no test model yet. The keyword API `calibsmoother!` now starts the trend index at 1 (was 0). Graphs (2026-12-22, `test/parity/posterior_graphs2`, case `pg2_cs`): as MATLAB's evaluate_smoother.m, the smoother graphs of plot_classical_smoother_results.m (`SmoothedShocks_<k>`, `SmoothedObservationErrors_<k>`, `HistoricalAndSmoothedVariables_<k>`, `Dynare.smoother_graph_results`; not after a failed OccBin smoother) and, when the model has estimated parameters with priors, the prior densities (`Priors_<k>`: dynare_estimation_init.m draws them, unless `plot_priors = 0` in an earlier estimation). `calib_smoother` has no graph option (the 7.2 preprocessor rejects `nograph`): MATLAB's `options_.nograph`, `nodisplay`, `graph_format` and `plot_priors` as earlier commands left them (`Dynare.persistent_graph_options`: set by `stoch_simul`, `estimation`, `forecast`); after `stoch_simul(nograph)` no graph, as MATLAB (`pg2_cs_ng`). SW2007 at its calibration: series within 3.8e-11, prior densities within 1.4e-13, files equal. Not drawn: the trend/unit-root path (`trend_calibsmoother!`). The OccBin smoother's own plots (2026-12-23, `test/parity/occbin_smoother_plots`, ported from +occbin/DSGE_smoother.m lines 577-682, `src/occbin/smoother_plots.jl`): the figures "OccBin smoothed shocks" (linear against piecewise-linear smoothed shocks, nine panels a figure, the shocks above 1e-8; text boxes "Linear", "Piecewise"), saved as `<model>/graphs/<model>_smoothedshocks_occbin<k>` (MATLAB's name; eps and fig as PNG), when the smoother stored its results (converged, cycling, or `smoother_debug` with more than one iteration, and `error_flag == 0`: none after error 322), whatever `nograph` (as MATLAB, pydynare #71), with the persistent `nodisplay` and `graph_format`; none with `smoother_inversion_filter` or `options_.occbin.smoother.plot = false`. Results: `Dynare.occbin_smoother_plot_results(context)` (one `OccbinSmootherPlotResults` per smoother run). NKM: every drawn number within 1.2e-12 on the Mac mini, except 5.4e-10 at the warning-322 fallback point (draw 241: the smoothed `epsg` of period 63, an absolute gap on 0.249; `test_occbin_smoother.jl` finds 3.4e-10 in the smoothed shocks there); structure, text boxes, files and the Visible property (nodisplay) equal, in 9 calib_smoother cases (nograph, nodisplay/pdf persisting from stoch_simul, IVF, smoother_debug, plot = false, error 322, warnings 320 and 322). Diffuse filter with diffuse periods where no nonstationary variable is observed (`Finf = 0`), with unit roots that the data don't identify, and the smoothed state in period 0 with `diffuse_filter`: 2026-12-24, `test/parity/covariance_checks/test_smoother_diffuse.jl` (18 cases, `kalman_algo` 3 and 4; 1157 checks and 54 `@test_broken` against results that bugs of MATLAB spoil). With OccBin constraints, `diffuse_filter` and `kalman_algo` 0 to 4 as MATLAB (2026-12-24, `test/parity/occbin_filter_options/test_occbin_filter_leftovers.jl`, 27 runs on NKM and NKM with a unit root): `diffuse_filter`, `kalman_algo` 3 and 4 set `lik_init = 3`, which persists for a later smoother command (MATLAB: also for a later `estimation`), for the piecewise smoother and for `smoother_inversion_filter` (`occbin_calib_smoother_diffuse!`). A unit root without them is an error, as in MATLAB. After `estimation(lik_init = 4 or 5)` (2026-12-25, `test/parity/lik_init45/test_lik_init45_calib.jl`): the initial variance of the estimation smoother, linear and OccBin; `smoothed_state_uncertainty` holds from the last `estimation` command (Known discrepancies, "`lik_init` 4 and 5"). |
| `forecast` | command | partial |  | `test/parity/forecast/test_forecast.jl` (fs2000, SW2007, a small model: `oo_.forecast` Mean, HPDinf, HPDsup and the measurement-error bands) | Ported 2026-12-21 from matlab/+forecasts/run.m, stochastic_classical.m, graph.m (`src/forecast.jl`: `forecast!`, results in `Dynare.forecast_results(context)`). Order 1 within 1.8e-15: `periods`, `conf_sig`, variable list, start at `histval`, measurement errors, `nograph`. Order 2 (simulated bands, MATLAB's 1000 draws replayed; measurement-error bands compared statistically) on fs2000, since the QuasiTriangular fix of 2026-12-21 (Known discrepancies). Order 3: written, no fixture. `varexo_det` at order 1 since 2026-12-21 and at order 2 since 2026-12-23 (see the `varexo_det` row). Graphs ported 2026-12-22 from +forecasts/graph.m (`test/parity/posterior_graphs2`, cases `pg2_fc`, `pg2_fc_me`, `pg2_fc_ng`, `pg2_est_fc`): twelve panels a figure on 3 × 4, the mean and both bounds as blue lines, no history; files `forcst_<k>` and, with measurement errors, `forcst_ME_<k>` (MATLAB: `forcst<k>`, `forcst_ME<k>`, no model prefix); `Dynare.forecast_graph_results`. Before, Dynare.jl's own layout (`pltorg`) and files `forecast_<k>`. `nograph`, `nodisplay`, `graph_format` as MATLAB, including the values an earlier command left (`stoch_simul(nograph)` then `forecast`: no graph, `pg2_fc_ng`). Every line within 2.8e-14 of MATLAB (SW2007, 13 variables; fs2000 with measurement errors, `conf_sig = 0.8`, `graph_format = (eps, pdf)`; the `forecast` option of `estimation` without MCMC 7.2e-13), files equal. The keyword API `forecasting!`, `recursive_forecasting!` is unchanged. After an MCMC (`estimation(forecast = ..., mh_replic > 0)`): forecasts per posterior draw, ported 2026-12-21 (`fs_est_fc_mh`, see the `estimation` row). After an MCMC with OccBin constraints: piecewise-linear, since 2026-12-25 (`test/parity/occbin_forecast_mcmc`). |
| `conditional_forecast` | command | ported |  | `test/parity/conditional_forecast/test_conditional_forecast.jl` (10 MATLAB runs, fs2000 and SW2007, MATLAB's recorded draws replayed; within 7.8e-13) | Ported 2026-12-21 from matlab/+conditional_forecasts/run.m, get_shock_paths.m (`src/conditional_forecast.jl`). `parameter_set` calibration and posterior_mode tested; posterior_mean, posterior_median, prior_mode, prior_mean written, untested; `mle_mode` and OccBin models raise an error. `controlled_varexo`, `periods`, `replic`, `conf_sig`, start at `histval`. |
| `conditional_forecast_paths` | block | ported |  | `test/parity/conditional_forecast` |  |
| `plot_conditional_forecast` | command | partial |  | smoke test (a png is written) | From matlab/+conditional_forecasts/plot.m; no MATLAB fixture covers the graphs. |
| `bvar_forecast` | command | ported |  | `test/parity/bvar` (on MATLAB's draws, 1e-9, RMSE included; a statistical check on Dynare.jl's own draws) | 2026-12-28. From matlab/+bvar/forecast.m. |
| `smoother2histval` | command | ported |  | `test/parity/occbin_nkm/test_occbin_tools.jl` (histval within 5e-14; a following `stoch_simul(periods)` starts from it), `test/parity/estimation_options3` (`outfile`) | Ported from matlab/smoother2histval.m: `period`, `invars`, `outvars`; after the linear smoother, both OccBin smoothers, and an MCMC (posterior mean). `outfile` (2026-12-21) writes MATLAB's dseries `.mat` (`INIT__`, `FREQ__`, `NAMES__`, `TEX__`, `OPS__`, `TAGS__`, `DATA__`; columns named after `invars`; declaration order where MATLAB uses decision-rule order): fs2000 and NKM files within 3.4e-14 of MATLAB's, and `histval_file` reads them back. One value differs after `histval_file`: an auxiliary variable for a lead (`AUX_ENDO_LEAD_66` of fs2000) is NaN in MATLAB and 0 in Dynare.jl (`@test_broken`; no simulation uses it). |
| `planner_objective` | command | ported |  | `test/parity/planner_objective` (value, first and second derivatives at MATLAB's steady state) | 2026-12-27. The objective is read from the preprocessor's JSON (`static_model_simple`, both formats) when a command needs it (`src/optimal_policy.jl`); with `language=julia` the preprocessor writes no function for it. External functions and functions outside Dynare's arithmetic (`erf`, `gammafn`) in the objective: an error. The 7.2 binary writes the second derivatives only when a command of the file has order 2: an error at order 2 otherwise. |
| `evaluate_planner_objective` | command | partial |  | `test/parity/planner_objective` (98 cases, 1e-9; printed text) | 2026-12-27. Orders 1 and 2, the linear-quadratic branch and perfect foresight, for Ramsey models: ported from matlab/optimal_policy/evaluate_planner_objective.m, build_two_dim_hessian.m and method 3 of matrix_solver/lyapunov_symm.m (Dynare 7.2). Results in `context.results.model_results[1].planner_objective_value`. Order 3 and above (MEX files `k_order_welfare`, `k_order_mean`, random draws): an error. `periods` and `drop` are read (they matter above order 2 only); the invalid JSON that both preprocessors write for them is repaired. After `discretionary_policy`: `test/parity/discretionary_policy`. After `osr`: `test/parity/osr`. Differences from MATLAB under Known discrepancies ("Planner's objective"). |
| `ramsey_model` | command | ported |  | `test/parity/ramsey_steady` (68 cases: steady state with auxiliary variables and Lagrange multipliers, `ghx`, `ghu`; 1e-9) | 2026-12-27. The steady state as MATLAB computes it: ported from matlab/evaluate_steady_state.m (Ramsey branch), optimal_policy/dyn_ramsey_static.m, optimization/csolve.m, solve1.m, lnsrch1.m (Dynare 7.2), in `src/steady_state/SteadyState.jl` (`evaluate_ramsey_steady_state!`). `instruments` supported (`ramsey_model!`, `src/optimal_policy.jl`); `planner_discount` arrives as a parameter; another option is an error. A `<model>_steadystate.m` file is an error, as elsewhere. The objective itself is not read yet (`evaluate_planner_objective`, next step). Differences from MATLAB under Known discrepancies ("Ramsey steady state"). |
| `ramsey_constraints` | block | ported |  | `test/parity/ramsey_constraints` (84 cases: paths with the multipliers, steady state, bounds and the periods in which they bind, status, homotopy, residual, welfare; 1e-9) | 2026-12-27. Both preprocessors write the block as complementarity conditions on the planner's first-order conditions; `perfect_foresight_solver(lmmcp)` solves the problem with MATLAB's LMMCP solver, ported from matlab/lmmcp/lmmcp.m, perfect-foresight-models/solve_stacked_problem.m and perfect_foresight_mcp_problem.m (Dynare 7.2) in `src/perfectforesight/lmmcp.jl`. `steady`, `stoch_simul`, `ramsey_policy` and the default perfect foresight solver ignore the bounds, as in MATLAB; the preprocessor rejects the block without `ramsey_model` or `ramsey_policy`. **The objective must be a loss**: see Known discrepancies ("ramsey_constraints"). |
| `ramsey_policy` | command | ported |  | `test/parity/planner_objective` (`policy_*`) | 2026-12-27. Deprecated: MATLAB's warning, then `stoch_simul` with its options and variable list and `evaluate_planner_objective`, as MATLAB's driver. `instruments` supported. |
| `discretionary_policy` | command | ported |  | `test/parity/discretionary_policy` (91 cases and 98 random problems of the solver, 1e-9: steady state, `ghx`, `ghu`, moments, IRFs, a simulation with MATLAB's draws, welfare, printed text, error messages) | 2026-12-27. Ported from matlab/discretionary_policy/discretionary_policy.m, discretionary_policy_initialization.m, discretionary_policy_1.m and discretionary_policy_engine.m (Dynare 7.2) in `src/discretionary_policy.jl`; the results are those of `stoch_simul`, then `evaluate_planner_objective`. Options: those of `stoch_simul`, `instruments`, `planner_discount`, `discretionary_tol`, `maxit`. Estimation under discretion, `check`, perfect foresight, OccBin, `calib_smoother`, the shock decompositions, `extended_path` and `varexo_det` raise an error. Differences from MATLAB under Known discrepancies ("Discretionary policy"). |
| `osr` | command | partial |  | `test/parity/osr` (77 cases: the objective at 1e-9 at all of MATLAB's evaluations and at fixed points, everything at MATLAB's optimum, csminwel replayed, error messages; the ends of the searches with the measured-noise criterion), `test/parity/solvopt_gradient` | 2026-12-27. Ported from matlab/+osr/run.m, objective.m, get_variance_of_endogenous_variables.m and the csminwel branch of optimization/dynare_minimize_objective.m (Dynare 7.2) in `src/osr.jl`. Both forms: `optim_weights` (order 1) and `planner_objective` (orders 1 and 2; Dynare 7.2's preprocessor only). `opt_algo = 4` (csminwel, the default), 8 (Dynare's simplex, `test/parity/simplex`), 9 (CMA-ES, `test/parity/cmaes_commands`) and, since 2026-12-28, 2 (simulated annealing, `test/parity/simulated_annealing`) and 101 (SolvOpt, `test/parity/solvopt`): all the optimizers of Dynare's own code that `osr` accepts. 2 and 9 accept `osr_params_bounds`. The others (1, 3, 7, 12, 102: MathWorks') raise an error that names them (`maxit` and `tolf` with 4 only, as MATLAB). Options: those of `stoch_simul`, `optim`, `maxit`, `tolf`, `silent_optimizer`, `huge_number`, `planner_discount`. `analytic_derivation` and `analytic_derivation_mode` (2026-12-28, `test/parity/analytic_derivation`): the analytic gradient in csminwel, with `optim_weights`; `opt_algo = 101` with `analytic_derivation` since 2026-12-29 (`test/parity/solvopt_gradient`). Order 3 and above with a planner objective, `varexo_det`, `ramsey_model` and `discretionary_policy` in the same file: errors. Results in `context.results.model_results[1].osr`. |
| `osr_params` | command | ported |  | `test/parity/osr` | 2026-12-27. |
| `optim_weights` | block | ported |  | `test/parity/osr` | 2026-12-27. The weight of a pair goes to one element of the matrix, as in MATLAB. |
| `osr_params_bounds` | block | ported |  | `test/parity/cmaes_commands`, `test/parity/osr` (errors) | 2026-12-27. With `opt_algo = 9` (CMA-ES) and, since 2026-12-28, 2 (simulated annealing, `test/parity/simulated_annealing`); MATLAB's message with 4, 8 and 101, which have no bounds. 1 (MathWorks' fmincon) isn't ported. The bounds stay, by position, when a later `osr_params` names other parameters (as MATLAB; tested). |
| `sensitivity` | command | partial |  | `test/parity/gsa_sobol`, `test/parity/gsa_stability`, `test/parity/gsa_mappings` | **Since 2026-12-30 (G1; a parallel session's port, inspected by the lead):** the samples (`Nsam`, `ilptau`, `pprior`, `prior_range`, `neighborhood_width`, `mode_file`) and the stability mapping (`stab`, `alpha2_stab`, `pvalue_ks`, `pvalue_corr`), with the figures, in `src/gsa/`. The default sample is Dynare's own Sobol sequence (the user's decision of 2026-12-30), ported from the source of the MEX `qmc_sequence` (mex/sources/sobol/ of Dynare 7.2; tables of Joe and Kuo extracted by `test/parity/gsa_sobol/make_tables.py`): the uniform numbers equal MATLAB's bit for bit in up to 1111 dimensions; the package Sobol.jl gives other points from the third dimension on. Stability mapping on Smets and Wouters, the NKM, `ls2003` and a small model: largest gap 1.7e-12 (the port's own figure). **Since G2 (2026-12-30, the same session):** `irf_calibration` and `moment_calibration` (for `sensitivity` only), the reduced form by Monte Carlo filtering (`redform`, `threshold_redform`, `namendo`, `namexo`, `namlagendo`, `ksstat_redform`, `alpha2_redform`), the fit (`rmse`, `datafile` and the options of the data and the filter, `lik_only`, `var_rmse`, `pfilt_rmse`, `istart_rmse`, `alpha_rmse`, `alpha2_rmse`), `load_stab` within a session; 1027 comparisons on Smets and Wouters, the NKM, `ls2003` and a small model, the likelihood and the fit at draws far from the mode with the measured-noise criterion (`make_noise.m`), three named corrections of MATLAB in the fixtures (README of the folder: `threshold_redform` stops unless `options_.TeX` is set; the RMSE at the `mode_file` scrambled, #124; `lik_only` always stops, #122). Not supported (clear errors): `redform` with `namendo` and without `threshold_redform` (an analysis of variance by a toolbox that is not part of Dynare; MATLAB stops there too), `ppost`, `load_redform`, `load_rmse`, `glue`, `loglinear`, `morris`, `identification` (G3), `ramsey_policy`, `discretionary_policy`. `estimation` after `irf_calibration` or `moment_calibration` raises an error (in MATLAB they are part of the prior: not ported). Open: at one draw of a timing run MATLAB's smoother stopped with "F is singular" where Dynare.jl went on (rcond 5.4e-10 against a limit of 1e-10 here; cause not established). What MATLAB does and is not reproduced: `test/parity/gsa_stability/README.md`. Tests (the lead's runs, Mac mini, Julia 1.13.6): 39, 633 and 22 checks for G1, 1027 and 22 for G2, without and with bounds checking and with the 7.2 build; fixtures from the Mac Pro (MATLAB R2025b, x86_64). |
| `irf_calibration` | block | partial |  | `test/parity/gsa_mappings` | For `sensitivity` only since 2026-12-30 (G2); `estimation` raises an error after the block (in MATLAB it is part of the prior). |
| `moment_calibration` | block | partial |  | `test/parity/gsa_mappings` | For `sensitivity` only since 2026-12-30 (G2); `estimation` raises an error after the block (in MATLAB it is part of the prior). |
| `identification` | command | partial |  | `test/parity/identification`, `test/parity/identification_strength`, `test/parity/params_derivs_order23`, `test/parity/identification_order23` | **Orders 2 and 3 since 2026-12-29 (I4): the derivatives of the decision rules and of the pruned state space, the Jacobians, checks, strength, sample and report; the reference at order 3 is MATLAB 7.2 with named corrections (a decision for the user). Not supported (errors): `gsa_sample_file`, `load_ident_files`, `ramsey_policy`, `discretionary_policy`, order 4.** **Order 1 is complete since 2026-12-28 (I3): the identification strength, the Monte Carlo sample (`prior_mc`, `prior_range`) with its analysis, and the figures (`test/parity/identification_strength`, 26 cases); left: orders 2 and 3, `gsa_sample_file`, `load_ident_files` (fails in MATLAB), `ramsey_policy` and `discretionary_policy`.** The text that follows is that of the first step. Order 1, at one point (2026-12-28): the five Jacobians (moments, spectrum, minimal system, reduced form, dynamic model), ranks, unidentified and collinear parameters, `checks_via_subsets`, `advanced` (brute force), MATLAB's report, `tex`. Results: `Dynare.identification_results(context)`. Errors: `order` 2 and 3, `prior_mc > 1`, `prior_range`, `gsa_sample_file`, `load_ident_files`, the options of the identification strength, `ramsey_policy` and `discretionary_policy`. Left out with a warning: the identification strength and the graphs. |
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
| `rplot` | command | ported |  | `test/parity/small_commands2` (the series plotted, x limits, titles, file names; not the picture) | 2026-12-28. From matlab/rplot.m (`src/small_commands.jl`): `rplottype` 0, 1, 2 (`options_.rplottype = n;`), `dsample`, exogenous variables; after `stoch_simul(periods)`, perfect foresight and `extended_path`. Written whatever `nograph`, as MATLAB. The TeX loader file is not written. |
| `dynatype` | command | ported |  | `test/parity/small_commands2` (the text file, identical) | 2026-12-28. From matlab/dynatype.m. Declared variables only, as MATLAB (no auxiliary variables). |
| `dynasave` | command | ported |  | `test/parity/small_commands2` (the `.mat` file read back: same variables and shapes) | 2026-12-28. From matlab/dynasave.m. |
| `verbatim` | block | partial |  | |  |
| `set_dynare_seed` | command | ported |  | `test/parity/small_commands/test_small_commands.jl` (`seed_*`: the forms are accepted and give reproducible, distinct draws; two runs give the same simulation), `test/parity/mcmc_options/test_mcmc_options.jl` ("every run starts from seed 0") | From matlab/set_dynare_seed.m (`src/small_commands.jl`); both preprocessors pass it as a native statement. Seeds Julia's default generator; MATLAB's random streams can't be reproduced, so the draws are never MATLAB's. As MATLAB (global_initialization.m line 143), every run starts with `set_dynare_seed('default')` before the statements of the `.mod` file (in `parser`, since 2026-12-22): `seed_none` equals `seed_default`, and two runs of the same file give the same simulations and MCMC results. Functions called afterwards on a context don't reseed. Opt-out as in MATLAB: `set_dynare_seed('clock')`. As MATLAB (ep/extended_path_initialization.m), every `extended_path` command resets the generator to seed 0. Differences in what the seed controls: Known discrepancies, "Random number streams". |
| `save_params_and_steady_state` | command | ported |  | `test/parity/small_commands2` (the text of the file; Smets and Wouters and an `endval` model) | 2026-12-28. From matlab/save_params_and_steady_state.m: declaration order, `%.16g`, `varexo_det` lines, the terminal side after `endval`. Before: the symbol table's order, no `varexo_det`, the initial side. |
| `load_params_and_steady_state` | command | ported |  | `test/parity/small_commands2` (each side reads the other's file) | 2026-12-28. Sets the current steady state as MATLAB's driver does. Fixed: a `varexo_det` value went into the parameter with the same index, and the steady state only into the `initval` arrays. |
| `compilation_setup` | command | missing |  | |  |

## Completion plan (agreed with the user on 2026-12-20)

The port is **complete** when phases 1 to 4 are done: every command they list is `ported`
(parity test passing, every option either supported or raising a clear error). Phases 5 and 6
were out of scope then; the user put them in scope on 2026-12-25 (below). Sizes are relative: S, M, L.

**Phase 0: decisions (user)**
- Preprocessor: the pinned jll predates Dynare 7.0 and no 7.2 build is registered. Build one,
  accept the gap (recorded under Known discrepancies), or wait. Open.

**Phase 1: Track B, OccBin estimation (the user's main interest)**
1. (S, done 2026-12-20) Option audit of `estimation`, `occbin_setup`, `occbin_solver`: each option of the 7.2
   manual and `default_option_values.m` either supported or raising a clear error; mark the
   finished rows `ported`.
2. (M) OccBin smoother (`smoother_inversion_filter`, the piecewise Kalman smoother; the linear
   smoother it builds on, `test/parity/smoother`, and the piecewise Kalman smoother,
   `test/parity/occbin_nkm/test_occbin_smoother.jl`, done 2026-12-20, with the IVF smoother,
   `.mat` data files, the `smoother_*` options of `occbin_setup`, `smoother_redux`, the smoother
   after an MCMC, `smoother2histval` and `occbin_write_regimes`). **Phase 1 target met
   2026-12-20:** Dynare 7.2's `NKM.mod` runs with only its inline MATLAB lines removed and its
   estimations match MATLAB's fixtures (`test/parity/occbin_nkm/test_nkm_full.jl`, which lists
   the removed lines). `occbin_graph` done 2026-12-22 (`test/parity/occbin_graph`).
3. (M) The estimation options most used (done 2026-12-20: `mode_compute = 4`, `optim`, `presample`,
   `lik_init` 1 and 2, `prefilter = 0`, `nodisplay`, `.mat` data; done 2026-12-21: `mode_check`,
   `filter_covariance`, `filter_decomposition`, `filtered_vars`, `prefilter = 1`,
   `loglinear`/`logdata`, `forecast` with and without an MCMC, `diffuse_filter` and `kalman_algo`
   for the likelihood, `mh_recover`, `load_mh_file`, `mh_tune_jscale`, `bayesian_irf`,
   `moments_varendo`, the estimation smoother with the diffuse filter, MATLAB's switch to the
   steady-state Kalman filter as an option that is off by default; done 2026-12-22: the MCMC convergence
   diagnostics and the graphs of the estimation command, `test/parity/mcmc_diagnostics` and
   `test/parity/posterior_graphs`). Done 2026-12-22: the graphs of `bayesian_irf`, of the posterior
   smoother and forecasts, of the forecasts and of `calib_smoother` (`test/parity/posterior_graphs2`).
4. (S, done 2026-12-20) Why newrat with the inversion filter takes a longer path than MATLAB's:
   the objective has jumps and MATLAB's own runs behave the same way (Known discrepancies);
   nothing to fix. Follow-up in step 3: `optim` for newrat (`MaxIter`, `TolFun`).
5. (M, done 2026-12-21: code, and the benchmark against MATLAB on the Mac Pro in
   `benchmark/RESULTS.md`) Speed:
   newrat's `mr_hessian` (one task per parameter), the ± pairs of `mr_gstep`, csminwel's
   `numgrad2` and the points of hessian.m are evaluated in parallel by `FDWorkers` (each task on
   its own `deepcopy(context)`, BLAS on 1 thread), with results bit-identical to the serial code
   for any task count on fs2000 and NKM, on both machines
   (`test/parity/newrat/test_newrat_parallel.jl`, compared with `isequal`). **SW2007 on the Mac
   Pro at `43ba5f4`** (2026-12-20): `time_newrat.jl` found the run with 2 tasks different from
   the serial one. Cause found 2026-12-21, not an x86 effect: the objective depended on the
   points evaluated before. Each steady-state computation started from the previous
   evaluation's steady state, which stays in the context, and SW2007's steady state was then
   solved numerically (its `steady_state_model` block assigns 7 of 40 variables); values
   differed by up to 11 ulps between copies of the context, on both machines once the same
   steady-state code ran (the M4 runs had been made on a tree with the rewritten steady state,
   which hid it). Fixed in `src/estimation/newrat.jl`: every evaluation of the mode search and
   of the Hessian after it starts its steady-state computation from one fixed point
   (`mode_search_steady_state_start`), as MATLAB's `dsge_likelihood` starts from
   `oo_.steady_state`; serial results are unchanged. `test_newrat_parallel.jl` now has an SW2007
   case and checks in every case that the objective is a function of the point alone;
   `benchmark/estimation_speed/check_purity.jl` is the diagnostic. The MCMC and the smoother after it had the
   same dependence and got the same fixed start (2026-12-21, `mh_log_posterior` in `mcmc.jl`,
   `posterior_smoother.jl`; MATLAB: posterior_sampler.m line 110 hands `oo_.steady_state` to
   every iteration, prior_posterior_statistics_core.m keeps it over the draws): the replays of
   MATLAB's chains are unchanged, and a new case of `test/parity/mcmc` (fs2000 with a
   numerically solved steady state) shows 19 of 20 draws changing value with the order of
   evaluation before and none now. Left: `conditional_forecast`'s density evaluation and every
   other caller of the steady state still start from the previous one (`solve_partial_block!`
   starts from the previous values of the unassigned variables); the cleaner design is to reset
   inside `DSGELogPosteriorDensity` itself.
   Default: `min(Threads.nthreads(), 4)` tasks (`MODE_SEARCH_MAX_TASKS`, set from the M4 timings
   and kept after the Mac Pro benchmark: SW2007 gains nothing beyond 2 to 3 tasks there, the
   Hessian of the OccBin models gains up to 12); `ntasks = 1` runs the serial code. newrat's line
   searches (`csminit1`) stay serial, which caps its gain at about 1.4x on the M4. The OccBin
   solver reuses its path arrays (allocations per likelihood: PKF 59.5 to 24.3 MiB, IVF 104 to
   16.8 MiB; values bit-identical) and `smoother_redux`'s filter works in preallocated arrays.
   Mac Pro, MATLAB Dynare 7.2 over Dynare.jl (2026-12-21, `benchmark/RESULTS.md`): time per
   evaluation of the objective in the mode search 8.5x (NKM, PKF), 10.8x (NKM, IVF), 3.0x
   (SW2007) with 1 task and 10.5x, 15.0x, 3.7x with 4; the Hessian 8.3x, 10.9x, 3.0x with 1 task
   and 22.9x, 35.1x, 4.2x with 4. The two programs' searches don't take the same path, so whole
   searches are not compared. Provisional M4 timings are in the same file; scripts in
   `benchmark/estimation_speed/`. Not done: speculative
   evaluation in `csminit1`; the small allocations of `occbin_kalman_update0!`; on SW2007 more
   than 4 tasks is slower than serial (the Kalman filter's small BLAS calls in
   KalmanFilterTools/OpenBLAS contend: verified 2026-12-25 from call stacks, the mutex of OpenBLAS's buffer allocator).

**Phase 2: Track A, `stoch_simul` at order 2 and 3**
1. (L, done 2026-12-21) IRFs at higher order (simulated, `pruning`), theoretical and simulated
   moments, option audit; parity tests. The decision rules at order 2 (a bug between two sibling
   packages) and order 3 (missing in KOrderPerturbations) come from two forks under the user's
   GitHub account, pinned in `[sources]` (agreed by the user on 2026-12-20).
2. (S, done 2026-12-20) Parity tests for `steady` and `check` (`test/parity/steady_check`), with the
   steady-state solver, `check` and `resid` ported from MATLAB.

**Phase 3: commands used around estimation**
- (M) `shock_decomposition` and its variants, `calib_smoother` (done 2026-12-20; `smoother2histval`
  done earlier except `outfile`); `forecast`, `conditional_forecast` (in progress).
- (S) `estimated_params_bounds`, `estimated_params_remove`, `dsample`, `set_dynare_seed`,
  `histval_file`, `resid`.

**Phase 4: deterministic simulation**
- (M, done 2026-12-21, with `extended_path` at orders 1 to 3 and the options of the
  expectation-errors commands) Option audit of `perfect_foresight_setup` and
  `perfect_foresight_solver`; `simul`, `perfect_foresight_with_expectation_errors_setup`/`_solver`,
  `extended_path` (`test/parity/perfect_foresight`, `test/parity/resid`).

**After phases 1 to 4 (the user's decision of 2026-12-25: "Please do all three, but start with 1 and 2 first")**
1. A tidy-up batch of the loose ends of the batches of 2026-12-24/25 (`calib_smoother` after `estimation(lik_init = 4 or 5)`,
   a forward-looking unit root with `lik_init = 1`, the comparisons with MATLAB still missing after an MCMC with OccBin, and
   SW2007/NKM coverage for what is tested only on fs2000). Branch `followups-2026-12-29`.
2. Speed of OccBin estimation (CLAUDE.md section 7): the objective first (PKF and inversion filter on NKM, bit-identical
   results), then the mode search and the MCMC around it. **Objective: done 2026-12-25** (commits `baa0499`, `dd22448`):
   the same floating-point calls without the repeated evaluations and allocations, and the look-ahead path of the solver
   stopped after the last period in which the constraint may bind (`occbin_last_doubtful_period`, with a derived bound of
   the rounding errors; one constraint that compares a variable with a constant level, a guess that ends relaxed,
   `curb_retrench` off; otherwise in full). One evaluation on NKM, M4, 1 thread: PKF 13.6 to 1.7 ms, inversion filter 27.2
   to 0.93 ms; MATLAB the same day 64.6 and 99.1 ms (`benchmark/RESULTS.md`, "third optimisation pass"). Results
   bit-identical on the M4 (Julia 1.12) and the Mac Pro (Julia 1.13): `benchmark/occbin_nkm/check_bits.jl`, to be run before
   and after any further change of these files. Internals that changed: `setup.difference` is a callable
   `OccbinDifference`; `OccbinDM` and `OccbinPKFModel` carry work arrays and serve one task at a time (the callers already
   give each task its own context). **Mode search and MCMC: looked at 2026-12-25** (commits `30ebd47`, `77b3886`,
   `924ab1d`): the sampler, newrat, csminwel and the Hessian add 0.0 to 0.2 % to the objective, so the objective itself was
   made faster again with the same bits (one LU for `det` and `inv`, no repeated products, products with the selection
   matrix `Z` as copies, only the periods of the path that the likelihood reads): one evaluation 1.68 to 1.09 ms (PKF) and
   0.92 to 0.59 ms (inversion filter); the MCMC of 2 chains of 2000 draws on NKM 7.84 to 4.74 s on one thread, MATLAB
   263.6 s the same day (`benchmark/RESULTS.md`, "fourth optimisation pass"). Every draw, search path and Hessian is
   bit-identical on 1 and 4 threads, on the M4 and the Mac Pro (`benchmark/estimation_speed/check_bits_search.jl`, to be
   run with `check_bits.jl` before and after any further change). **What limits several tasks** (verified from call
   stacks): the mutex of OpenBLAS's buffer allocator, taken by every small BLAS call, and newrat's serial line searches.
   **Linear likelihood: done 2026-12-25** (KalmanFilterTools fork, branch `lagged-states`, `12491c5`; Dynare.jl `2645a26`):
   `kalman_likelihood` has the optional keyword `lagged_states`, which `filter_loglikelihood!` passes: the covariance
   update and the gain leave out the observed variables that are not lagged (7 of the 27 states of SW2007). SW2007: one
   evaluation about a fifth faster on both machines (M4: mode search 1.009 to 0.799 s, Hessian 1.633 to 1.280 s, one
   task); MATLAB over Dynare.jl on the Mac Pro 3.1x to 3.8x per evaluation of the search. Bit-identical on the M4 and on
   the Mac Pro under Julia 1.13 and 1.10 (`benchmark/estimation_speed/check_bits_filter.jl`, new, with the two other bits
   scripts: run all three before and after a change of the filters). The package makes the old calls where the range
   misses a nonzero column of `T`, with non-finite or huge elements, after a period whose F is not positive definite, and
   for models with fewer than 4 states. A package test of 2026-12-24 (`test_diffuse_variance_selection.jl`) failed on the
   Mac Pro by 1.26e-8 against a tolerance of 1e-8: its Float64 reference was the imprecise side; the reference is now
   computed in high precision and the tolerance is 1e-9 (largest gap 5.1e-12). The mode search and the Hessian on the Mac
   Pro against MATLAB with the new objective are in `benchmark/RESULTS.md` (fourth pass).
   **Next:** (a) the first-order solution: LAPACK's reordering of the generalized Schur form is about 100 of the 161 µs
   of `gges` on SW2007, and taking out the variables that stand alone in a row of the pencil leaves 23 of 32 rows; either
   gives other last bits, so it needs a decision on comparing at a tolerance; (b) the data pattern of missing
   observations is rebuilt at each evaluation (8 µs, nearly all of the filter's allocations); (c) an OpenBLAS with thread-local buffers, or another way round the allocator's mutex: a new library, the
   user's decision; (d) line searches evaluated ahead in parallel (tried: 9 to 16 % on NKM with the PKF only; worth
   another look after (c)); (e) `@debug` in the objectives costs 5.8 µs per call through the logger of `src/logging.jl`
   (0.5 to 1 %); (f) the two-constraint solver has no early stop.
   **The user's decisions of 2026-12-26** ("Please proceed with these two items. The widening can be done after."):
   (i) for the first-order solution, results may differ from the previous ones in the last digits, as long as every
   parity test against MATLAB still passes at its existing tolerance (nothing loosened, listed or weakened); every other
   speed change stays bit-identical; (ii) a way round the lock of OpenBLAS's buffer allocator may be looked for, a new
   binary dependency included; the default library is not changed without a result to show the user. Both on
   `followups-2027-01-01`.
   **The first-order solution (i): done 2026-12-26** (LinearRationalExpectations fork, branch `deflation`, `8cc14af`;
   Dynare.jl `8b63eeb` and the pin after it). The rows of the solver's pencil that involve a single stable state variable
   (exogenous processes, typically) are taken out one after the other, and LAPACK's `gges` works on the rest (23 of 32
   rows on SW2007): the first-order solution 206 to 124 µs and one evaluation 954 to 870 µs on the M4. Models with fewer
   than two such rows (NKM, fs2000) keep the whole pencil and their bits. **Results move for the others**: decision rules
   by at most 1.1e-11 on SW2007 and less on 18 other models of the DSGE_mod sweep (two more, Garcia-Cicco and
   Gali-Monacelli, are ill conditioned and keep the whole pencil); the SW2007 likelihood by 2.8e-11 at points with
   |log likelihood| < 5000, more at extreme points, where the likelihood's own rounding is as large; Dynare.jl's own
   free-running searches end at other points (newrat on SW2007 after 3 iterations: 1543.83 for 1544.98; the old path
   varies as much when its start is nudged by a few ulp). Every parity test passes at its tolerance. Anything but a clear
   success is solved again on the whole pencil, whose exceptions, eigenvalues and Schur vectors are then the reported
   ones: a Blanchard-Kahn failure, a LAPACK error, a possible 0/0 eigenvalue, a solution with a norm of `g2` above 200 (the
   two paths then differ by more than rounding, about as the square of that norm, and neither is the better one against
   256-bit solutions; 200 is a compromise: at most 1.1e-10 of the largest coefficient in 382 000 random models), and three
   or more eigenvalues within 1e-3 of the stability radius (the whole pencil's verdict stands). In extreme random models
   the two paths can still reach different verdicts (4 of 1.68 million; no real model). `check` and the rank condition of
   the estimation objective read the Schur vectors and ask for the whole pencil. Switch: `GeneralizedSchurOptions(deflation
   = false)`, or `LRE_DEFLATION=0` in the environment for a whole run, which reproduces the previous bits (the three bits
   scripts, on both machines). **A check that changed:** `unit_root_moments`, `ur_mcc_o2` mean (a unit root at order 2:
   MATLAB's mean is NaN or -Inf for every variable): Dynare.jl's is now NaN or an infinity too, where it was finite, and
   the `@test_broken` is a test that counts any two non-finite values as equal (the sign of an infinity there depends on
   a rounding residue and differs between Julia versions). **The radius shared by parallel tasks: fixed 2026-12-26** (FastLapackInterface fork,
   made with the user's yes of that day, branch `thread-criterium`, `699175c`, pinned in `[sources]`). The package kept
   the radius of its preset eigenvalue selections in one global variable, so a `gges!` or `gees!` in one task could
   select with the radius of another; the solver (`id`, (1+1e-6)^2) and the Lyapunov solvers of
   LinearRationalExpectations (`ed`, 1-1e-6) use different radii. Reproduced: two threads with two radii got a wrong
   number of selected eigenvalues in most calls; in Dynare.jl, with 4 tasks, 6 to 10 % of the likelihood evaluations of
   a small model with an unobserved random walk gave another outcome (mostly a false Blanchard-Kahn failure), and 67 of
   120 000 of a model with `c = c(+1) + y`, whose likelihood is finite, an exception. Only models with a root within
   about 1e-6 of 1 were exposed (SW2007 and NKM are not). The radius is now kept per thread, written immediately before
   the LAPACK call. Serial results are identical to the last bit (24 000 random calls; the three bits scripts on the
   M4), with no measurable change in speed. Tests: the package's `test/schur_threads_test.jl` and Dynare.jl's
   `test/test_parallel_unit_root.jl` (4 tasks against the serial results; effective with several threads only); both
   fail with the old package. The package's Schur tests pass on the Mac mini (Julia 1.12) and on the Mac Pro under Julia
   1.13 and 1.10 (not run: its `Pkg.test()` environment, which needs MKL). Full suite at `beafd56`: 90 test sets pass
   on the Mac mini and on the Mac Pro under Julia 1.13 and 1.10, with the counts of the batch before plus the new set.
   The argument relies on Julia's rule that finalizers don't switch tasks. Known and left in
   that package (fixing them changes results; Dynare.jl is not affected): its Float32 `gees!`/`gges!` with a selection
   read the eigenvalues as Float64, and `rp` is `>` in `gees!` but `>=` in `gges!` and its manual. The reordering inside `gges` is still about 30 of its 88 µs on SW2007; less would need
   PolynomialMatrixEquations or FastLapackInterface. Measured on both machines (`benchmark/RESULTS.md`): about 7 % off
   the SW2007 mode search and 8 % off its Hessian on one task (Mac Pro: 4.1 and 4.0 times faster than MATLAB, from 3.8 and
   3.7); NKM unchanged. Full suite at `b47d53c`: 89 test sets pass on the Mac mini (Julia 1.12) and on the Mac Pro under
   Julia 1.13 and 1.10; the package's own tests pass on the three set-ups (9366 checks in the new set).
   **The lock (ii): an opt-in is in place, 2026-12-26.** `benchmark/blas/` builds OpenBLAS 0.3.29 with thread-local
   buffers and a patch for the locks its allocator still takes; with `dgges` from the reference LAPACK 3.12.0 the results
   are bit-identical to Julia's library on the M4 (the three bits scripts; the full suite passes with it), the Hessian is
   about twice as fast on 4 tasks (SW2007 0.761 to 0.362 s, NKM with the PKF 0.057 to 0.027 s) and chains keep scaling.
   Selected with the environment variable `DYNARE_BLAS`, read when Dynare.jl is loaded (`src/blas_library.jl`,
   `Dynare.forward_blas_libraries`; `test/test_blas_library.jl`); unset, nothing changes. **Built and checked on the Mac Pro, 2026-12-27** (with the user's
   yes; x86_64, Julia 1.13.2, OpenBLAS 0.3.30, in the git-ignored `benchmark/blas/build/` of the checkout there): the
   three bits scripts give the files of Julia's library except the sign bit of NaN likelihoods (compiler-dependent on
   x86_64; the scripts print every NaN as one value since then); the Hessian on 12 tasks is 2.5 (SW2007) to 4.1 times
   (NKM with the PKF) faster than with Julia's library at its best task count, one task 2 to 5 % slower
   (`benchmark/RESULTS.md`); the full suite under Julia 1.13 passes with it there (`beafd56`, 90 test sets, the counts
   of the run with Julia's library). Not checked under Julia 1.10 (OpenBLAS 0.3.23; the patch applies to its source). **The
   user's decisions of 2026-12-27:** make a package of it and the default, if performance is improved; and report the
   patch to OpenBLAS (posted the same day at the user's request as OpenMathLib/OpenBLAS issue 6421, text in `upstream-reports/openblas/`; the lock sites
   are unchanged in OpenBLAS's develop branch of 2026-12-26). Open for the package: one library per architecture and
   per OpenBLAS version of the supported Julia releases (0.3.23, 0.3.29, 0.3.30), where the artifacts are hosted, and
   what "the default" does on one task, where the Mac Pro build is 2 to 5 % slower. With the lock gone, `MODE_SEARCH_MAX_TASKS = 4` and line searches evaluated ahead are worth
   measuring again.
3. Widening the port: phases 5 and 6 below are now in scope, after 1 and 2, with the open preprocessor question
   (no registered 7.2 build). CLAUDE.md section 2 says so since 2026-12-26 (updated at the user's request).

**Phases 5 and 6 (in scope since 2026-12-25, after the two steps above)**
- Phase 5, optimal policy: `ramsey_policy`, `discretionary_policy`, `osr`,
  `evaluate_planner_objective`.
  **Survey of 2026-12-27** (agent's survey, spot-checked by the lead; MATLAB runs on the stock files, Mac mini):
  - *Today.* `planner_objective!` is an empty function and `ramsey_model` sets a flag (`instruments` ignored);
    `ramsey_policy`, `discretionary_policy`, `osr`, `optim_weights`, `evaluate_planner_objective` are unrecognized
    statements. `ramsey_constraints` never arrives as a statement: both binaries turn it into a
    `complementarity_condition` on the first-order condition, so `ramsey_constraints!` is dead code.
  - *The Ramsey model itself is the preprocessor's work* (multipliers `MULT_i`, the first-order conditions first), and
    MATLAB solves it as an ordinary model: on `cgg_ramsey` Dynare.jl's `ghx` and `ghu` are within 3e-15 and 1.1e-14 of
    MATLAB's. What fails is the steady state: `nk_ramsey_1`, `nk_ramsey_2`, the installed `nk_ramsey_steady_file` and
    `test1` (ramsey_constraints) stop there. MATLAB checks a steady-state file on the original equations, then always
    calls `dyn_ramsey_static.m` (solves for the instruments or the original variables, multipliers from `-A\y`);
    Dynare.jl minimises the residual norm with LBFGS and ignores the instruments.
  - *With `language=julia` the preprocessor writes no function for the objective or for the multipliers' Jacobian*
    (MATLAB gets `+objective/static_*.m` and `ramsey_multipliers_static_g1.m`): the objective is only in the JSON of
    `planner_objective`, as expression strings, and the 7.2 binary leaves its Hessian empty for a model solved at
    order 1 (the pinned build writes it).
  - *Binaries.* The pinned build rejects `osr` with a `planner_objective` (7.2 accepts it); for `osr` with
    `optim_weights` 7.2 adds the parameter `optimal_policy_discount_factor` before each `osr`. Both write invalid JSON
    for `evaluate_planner_objective(periods = ..., drop = ...)` (not repaired yet).
  - *Dependencies.* `discretionary_policy` and `osr` with a planner objective both call `evaluate_planner_objective`
    (`osr` at every step of the optimizer); `ramsey_policy` is `stoch_simul` followed by it. Above order 2 the welfare
    comes from the MEX files `k_order_welfare` and `k_order_mean` with random draws: no `.m` to port from. The bounded
    `osr` examples use `opt_algo = 9` (CMA-ES), which Dynare.jl lacks.
  - *MATLAB values seen* (not fixtures): welfare of `nk_ramsey_osr` -51.15717757 unconditional; `dennis_1` 100.22591725;
    `Gali_discretion` 56.65722380; `ramsey_histval` not run (its helper file was not copied).
  **Order of work** (lead, 2026-12-27; each step with its parity test):
  1. (done 2026-12-27, `test/parity/ramsey_steady`) The Ramsey steady state as MATLAB computes it
     (`evaluate_steady_state.m`, `dyn_ramsey_static.m`), with `instruments` and a block conditional on them. The
     objective is not read from the JSON yet: the steady state doesn't need it.
  2. (done 2026-12-27, `test/parity/planner_objective`) `evaluate_planner_objective` at orders 1 and 2 and under
     perfect foresight (order 3 and above: an error until a way to port the MEX routines is decided); the JSON
     repair for its options.
  3. `ramsey_policy` (done 2026-12-27, same test), then `ramsey_constraints` with perfect foresight (`test1`; done 2026-12-27,
     `test/parity/ramsey_constraints`, with a port of MATLAB's LMMCP solver).
  4. (done 2026-12-27, `test/parity/discretionary_policy`) `discretionary_policy` (four files, 568 lines, no MEX)
     without estimation under discretion.
  5. (done 2026-12-27 for `opt_algo = 4`, `test/parity/osr`) `osr` with `optim_weights` and with a planner objective
     (7.2 binary). Done 2026-12-27: 8, the simplex (`test/parity/simplex`), and 9, CMA-ES (`test/parity/cmaes`, `test/parity/cmaes_commands`), in `osr` and in `estimation`. Done 2026-12-28: 2, simulated annealing, and 101, SolvOpt; `analytic_derivation` (`test/parity/analytic_derivation`).
  **Tests of the batch on the three set-ups** (2026-12-27, the lead's runs; "pinned" is the default preprocessor, "new" the
  local 7.2 build):
  - Mac mini (Julia 1.12), full suite in a clean copy at `97a19ea`: 94 test sets pass with the pinned build and with the
    new one. With the new build the four new sets have more checks (cases the pinned build rejects): `osr` 13769 and 1
    broken against 9563 and 1, `discretionary_policy` 17047 and 2 against 16429 and 2.
  - Mac Pro, full suite at `130bd13` (before `osr`): 93 test sets pass under Julia 1.13 and under 1.10, with the pinned
    build and with the new one. At `97a19ea` with the pinned build: 94 sets pass under Julia 1.13; under 1.10 every
    file passes except one check of the `osr` test, the number of evaluations of one ill-conditioned search
    (`taylor_steady_numerical`: 133 for MATLAB's 135, same iterations, results at 0.02 of their measured-noise bounds).
    MATLAB's own nudged runs keep 135, so the criterion doesn't cover it: `@test_broken` on x86_64 under Julia 1.10
    only (`d74d81b`). At `d74d81b` the `osr` test passes there in the four combinations (9563 and 1 broken under
    1.13, 9562 and 2 under 1.10, pinned; 13769 and 1, 13768 and 2, new): the measured-noise bounds, taken from MATLAB
    on the M4, hold on the other machine.
  - Differences between set-ups, all known: csminwel (64 and 2 broken on the M4, 65 and 1 on the Mac Pro), newrat (60
    and 8, 61 and 7), `stoch_simul` (one more broken check on the Mac Pro), the planner objective (835 and 6 on the
    Mac Pro under Julia 1.13; 834 and 7 on the M4 and under 1.10), the estimation options under Julia 1.10 (872 and 4
    for 876).
  - LinearRationalExpectations at the new pin: the package's tests pass on the Mac mini; the three bits scripts print
    the same lines with the old and the new pin on the M4 (7929, 12231 and 11887 lines).
  **Second batch of phase 5** (2026-12-27 and 28, branch `followups-2027-01-04`: the simplex and CMA-ES in `osr` and `estimation`,
  `ramsey_constraints` with MATLAB's LMMCP solver), **tested on the three set-ups** (the lead's runs):
  - Mac mini (Julia 1.12), full suite in a clean copy at the head `1d80f6b`: "Testing Dynare tests passed" with the pinned
    preprocessor and with the 7.2 build, 98 test sets each.
  - Mac Pro, Julia 1.13, full suite at `1d80f6b`: passed with the pinned preprocessor and with the 7.2 build, 98 test sets each.
  - Mac Pro, Julia 1.10, every file of the suite run separately: no file fails, 98 test sets, with the pinned preprocessor (at
    `2c932d4`, which differs from the head by the last lines of `test/runtests.jl` and one model file, not run by this protocol)
    and with the 7.2 build (at the head).
  - New differences between set-ups, recorded with their tests: one check of the CMA-ES test (`scales_wide`, generations)
    fails the measured-noise criterion on x86_64 and is `@test_broken` there; `g04` (Stock_SIR_2020) fails in its first Newton
    solve on arm64 and solves on x86_64, where its path is 3.6e-4 from MATLAB's (`@test_broken` on the path); the
    `ramsey_constraints` test has one more check where PATHSolver loads (`Pkg.test()`). The older ones are unchanged
    (csminwel, newrat, `stoch_simul`, the planner objective, the estimation options and one `osr` count under Julia 1.10).
  - Speed: not measured again; the batch adds commands and optimizers and doesn't touch the likelihood code
    (`benchmark/RESULTS.md` stands).
  **End of phase 5 and first batch of phase 6** (2026-12-28, branch `followups-2027-01-05`: models without lags, simulated
  annealing and SolvOpt, `model_comparison`, BVAR, the LaTeX commands, the small commands, `model_info`/`model_diagnostics`,
  `heteroskedastic_shocks`, ten draft reports), **tested on the three set-ups** (the lead's runs, all at the head `0db7d42`):
  - Mac mini (Julia 1.12), full suite in a clean copy: "Testing Dynare tests passed" with the pinned preprocessor and with
    the 7.2 build, 112 test sets each.
  - Mac Pro, Julia 1.13, full suite: passed with the pinned preprocessor and with the 7.2 build, 112 test sets each.
  - Mac Pro, Julia 1.10, every file of the suite run separately: no file fails, 112 test sets, with each preprocessor.
  - Found by the first run of the new tests on the Mac Pro and corrected before the full runs (`0db7d42`): the second run of the
    preprocessor of the BVAR commands failed under Julia 1.10 (it now goes through `run_dynare`); the no-lags test compared a
    near-infinite eigenvalue at 1e-9 (now counted, as in `test/parity/steady_check`); the steady state of `ramsey_inst_equal`
    (`model_info` test) is MATLAB's on x86_64 and `@test_broken` on arm64 only. The heteroskedastic filter, both optimizers,
    `model_comparison`, the LaTeX and the small commands have the same counts on the three set-ups; the pinned x86_64 binary gives
    the blocks of the arm64 one on the models of the `model_info` test.
  - Differences between set-ups: the known ones (csminwel, newrat, `stoch_simul`, the planner objective, the estimation
    options and one `osr` count under Julia 1.10, the CMA-ES check and `g04` on x86_64, one `ramsey_constraints` check where
    PATHSolver loads), and the `model_info` one above.
  - Speed: the ordinary likelihood was checked before and after the heteroskedastic filter, bits and time
    (`benchmark/RESULTS.md`, 2026-12-28): unchanged.
  **Second batch of phase 6** (2026-12-28, branch `followups-2027-01-06`: the parameter derivatives at order 1, the slice sampler and the
  sampler options, `data(file=)` and `init2shocks`, `perfect_foresight_controlled_paths`, IRF matching), **tested on the three set-ups**
  (the lead's runs, all at the head `dd1ee4c`, except the Mac mini's full suite, at `c061fa4`, before the change of the two test files, which
  were then run again there: 581 and 739 + 87 + 16):
  - Mac mini (Julia 1.12), full suite in a clean copy: "Testing Dynare tests passed" with the pinned preprocessor and with
    the 7.2 build, 122 test sets each.
  - Mac Pro, Julia 1.13, full suite: passed with the pinned preprocessor and with the 7.2 build, 122 test sets each.
  - Mac Pro, Julia 1.10, every file of the suite run separately: no file fails, 122 test sets, with each preprocessor.
  - Found by the first run of the new tests on the Mac Pro (at `c061fa4`) and handled in the tests before the full runs (`dd1ee4c`), without a
    change of a tolerance: a point of the IRF-matching test on the edge of the Blanchard and Kahn conditions, where rounding decides whether
    the model has a solution, and the standard deviation at the end of one search, which fails the measured-noise criterion under Julia 1.13
    on x86_64 (`@test_broken` there; entry "IRF matching" below); the finite-difference self-check of the parameter derivatives of Smets
    and Wouters (`@test_broken` on x86_64; entry I0 below). The comparison rule of the IRF-matching test let an infinite value of MATLAB
    match any value: corrected.
  - The slice sampler, the sampler options, the `data` command, `init2shocks` and the controlled paths have the same counts on the three
    set-ups. Parameter derivatives: 739 on the M4, 735 and 4 broken (Julia 1.13) and 737 and 2 broken (1.10) on the Mac Pro. IRF
    matching: 581 on the M4, 577 and 2 broken of 579 (1.13) and 578 and 1 broken of 579 (1.10) on the Mac Pro.
  - Differences between set-ups besides these: the known ones (csminwel, newrat, `stoch_simul`, the planner objective, `model_info`, the
    estimation options and one `osr` count under Julia 1.10, the CMA-ES check and `g04` on x86_64, one `ramsey_constraints` check where
    PATHSolver loads).
  - Speed: not measured again; the batch adds commands and a sampler and doesn't touch the likelihood code (`benchmark/RESULTS.md`
    stands).
  **Third batch of phase 6** (2026-12-28, branch `followups-2027-01-07`: `analytic_derivation` in estimation and `osr`, GMM and SMM,
  DSGE-VAR, identification at order 1), **tested on the three set-ups** (the lead's runs, at `8933665`; the GMM test alone again at
  `6f8fbf5`):
  - Mac mini (Julia 1.12), full suite in a clean copy: "Testing Dynare tests passed" with the pinned preprocessor and with
    the 7.2 build, 127 test sets each.
  - Mac Pro, Julia 1.10, every file of the suite run separately: no file fails, 127 test sets, with each preprocessor.
  - Mac Pro, Julia 1.13: the full suite stopped at the GMM and SMM test with both preprocessors (83 test sets passed before it): six checks
    at the end of the search of `ansch_gmm` failed. The same file run alone there passed. **The cause is the option `--check-bounds`**:
    `Pkg.test` passes `--check-bounds=yes` up to Julia 1.12 and no longer does in 1.13, the lead's separate runs pass it, and the option changes
    the rounding of the build. The test now marks the quantities that fail by set-up, without a change of a tolerance (entry "GMM and SMM"
    below, with the finding that matters to a user: on x86_64 under Julia 1.13 as a user runs it, that search ends at a worse point than
    MATLAB's). After the change (`6f8fbf5`) the file gives, with and without the option: 1549 and 1548 + 1 broken on the M4; 1543 + 6 broken
    and 1549 under Julia 1.13, 1548 + 1 broken and 1549 under 1.10 on the Mac Pro (1546 + 6 broken of 1552 with the 7.2 build under 1.13).
    The 44 test sets after it were run separately under Julia 1.13 with each preprocessor: none fails. The full suite under 1.13 to its
    end is the one of the fourth batch, whose branch contains this one.
  - The four new tests have the same counts on the three set-ups (`analytic_derivation` 488, DSGE-VAR 957 and 104, identification 2310),
    except the GMM and SMM test as above. On x86_64 the four points of "DSGE-VAR: other options" that MATLAB's noise decides pass.
  - Differences between set-ups besides these: the known ones (as for the second batch).
  - Speed: not measured again; the batch adds commands and doesn't change the likelihood code that `benchmark/RESULTS.md` times
    (`analytic_derivation` is an option, off by default as in MATLAB).
  **Fourth batch of phase 6** (2026-12-28, branch `followups-2027-01-08`, on top of the third: the block `shock_paths`, a date plus an
  integer as a period in `shocks`, `mshocks` and the controlled paths, the remaining options of `estimation` (E12), the identification
  strength, sample and figures (I3)), **tested on the three set-ups** (the lead's runs):
  - Mac mini (Julia 1.12), full suite in a clean copy of the tree of `8c4c50d` before the change of the GMM test: "Testing Dynare tests
    passed" with the pinned preprocessor and with the 7.2 build, 132 test sets each.
  - Mac Pro, Julia 1.13, full suite at `8c4c50d`: passed with the pinned preprocessor and with the 7.2 build, 132 test sets each. This
    run is without bounds checking (what `Pkg.test` does in Julia 1.13), and it covers the third batch too.
  - Mac Pro, Julia 1.10, every file of the suite run separately at `8c4c50d`: no file fails, 132 test sets, with each preprocessor.
  - **The suite without `--check-bounds=yes` on the Mac mini** (new: the setting a user runs, never run there before, because `Pkg.test`
    of Julia 1.12 forces the option; every file of the suite run separately, with each preprocessor): the same counts as the full suite
    but for two tests whose listed points depend on the rounding, the GMM and SMM test (all pass there) and one end point of the newrat
    test, marked broken on arm64, which passes there (the mark now depends on the option, `011df76`: 61 + 7 broken without it, 60 + 8
    with it). The checks that need PATHSolver are not run by this runner (`test_sparsegrids.jl`, one check of `ramsey_constraints`).
  - The new and changed tests have the same counts on the three set-ups: `shock_paths` 5 and 11 (pinned preprocessor: the errors) or 1584
    and 13 (7.2 build), the estimation options 1388 and 50, the identification strength 3054 and 26, identification at order 1 2354,
    the controlled paths 923 + 25 broken (pinned) or 1258 + 5 broken (7.2 build).
  - Differences between set-ups: the known ones (csminwel, newrat, `stoch_simul`, the planner objective, `model_info`, the CMA-ES check,
    the perfect foresight cases of x86_64, the parameter derivatives, IRF matching, the estimation options and one `osr` count under
    Julia 1.10, the `ramsey_constraints` check where PATHSolver loads) and the GMM and SMM test as recorded for the third batch.
  - Speed: not measured again; the batch adds commands and options and doesn't change the likelihood code that `benchmark/RESULTS.md`
    times.
  **Fifth batch of phase 6** (2026-12-29, branch `followups-2027-01-09`, on top of the fourth: the analytic derivatives of the moments
  of `method_of_moments` at order 1 (E11), `estimation` at orders 2 and 3 with the nonlinear filters (E13), identification at orders 2
  and 3 (I4); then the draft reports 15 to 54 of faults of Dynare 7.2, `f0b592f`), **tested on the three set-ups, and on a fourth: the
  Mac mini under Julia 1.13** (the lead's runs):
  - Mac mini, Julia 1.12.5 (`Pkg.test`, with bounds checking), full suite in a clean copy of the tree of `8374cb8`: "Testing Dynare
    tests passed" with the pinned preprocessor and with the 7.2 build, 139 test sets each.
  - Mac Pro, Julia 1.13.2 (`Pkg.test`, without bounds checking), full suite at `8374cb8`: passed with each preprocessor, 139 test sets.
  - Mac Pro, Julia 1.10.12, every file of the suite run separately with bounds checking at `8374cb8`: no file fails, 139 test sets,
    with each preprocessor.
  - Against the fourth batch, on each set-up: seven new test sets (the derivatives of the decision rule of orders 2 and 3: 441;
    identification at orders 2 and 3: 1058, and its limits and messages: 12; the analytic derivatives of the moments: 635; the nonlinear
    filters: 1979; the matrices with derivatives: 41; the pruned state space and its derivatives: 448) and two counts changed by the
    batch (IRF matching one check fewer, identification at order 1 2354 to 2353). The differences between set-ups are the known ones.
  - **The Mac mini moved to Julia 1.13.6 on 2026-12-29** (the user's request; 1.12.5 stays as `julia +1.12.5`; OpenBLAS 0.3.30 instead of
    0.3.29, and `Pkg.test` without bounds checking). The first full suite there stopped at an unexpected pass, so every file was run on
    its own with each preprocessor: 139 test sets, four files differ from the 1.12.5 record, the same four with each preprocessor. The
    four were rerun under 1.12.5 without bounds checking (as the 1.12.5 record) and under 1.13.6 with it (as 1.13.6 without): the cause
    is the Julia version, not the option.
    - *SolvOpt:* the Hessian after the 10 iterations of `sw_all_iter`, marked broken, meets the criterion in all 1296 entries there (2
      miss on the Mac mini under 1.12.5 and on the Mac Pro under 1.13.2, 3 under 1.10). The mark now leaves that set-up out.
    - *IRF matching:* a standard deviation at the end of the search of `rbc_bayes` is 2.8e-6 from MATLAB's, bound 2.0e-6 (9.3e-7 under
      1.12.5): broken there as it already is on x86_64 under Julia 1.13.
    - *Identification:* `kron_strength` stopped with a `DomainError`, a negative diagonal element of the inverse of a singular matrix.
      A fault of the port, fixed (`fdaf583`: NaN; Known discrepancies, identification strength).
    - *DSGE_mod sweep:* Garcia-Cicco et al. (2010) at order 3 is 1.6e-8 from the fixture (1.3e-10 under 1.12.5), outside MATLAB's
      measured noise too: broken on that set-up, with the cause found ("Decision-rule sweep" below; Decisions pending).
    No tolerance was changed and no point was listed as ill conditioned (`17b3c31`). After these changes: the five test files concerned
    pass on the Mac mini under 1.13.6 and under 1.12.5 with bounds checking, and on the Mac Pro under 1.13.2 and 1.10.12 with each
    preprocessor (SolvOpt 8066 + 1 broken there, IRF matching 576 + 2 and 577 + 1 of 578, the sweep 119 + 5 broken); and the full suite
    passes on the Mac mini under 1.13.6 in a clean copy of `afca4a6`, "Testing Dynare tests passed" with each preprocessor, 139 test
    sets. Against the 1.12.5 record there: the sweep 118 + 6 broken (119 + 5), GMM and SMM all pass (1 broken with bounds checking),
    IRF matching 579 + 1 broken (580), newrat 61 + 7 broken (60 + 8 with bounds checking), SolvOpt without its broken Hessian check,
    and the new check of the strength (27 for 26). The full suites of the other three set-ups were not run again after `8374cb8`:
    the later commits change one line of the identification strength, three marks that only an arm64 machine under Julia 1.13 sees,
    notes and draft reports.
  - Speed: the batch doesn't change the linear or OccBin likelihood code that `benchmark/RESULTS.md` times. One evaluation of the NKM
    objective was timed on the Mac mini under both Julia versions (`benchmark/RESULTS.md`, last section): unchanged within the spread
    of the rounds (PKF 1.10 ms under each, inversion filter 0.59 ms; MATLAB 64.6 and 99.1 ms), with values that differ by 1e-12
    to 3e-12 between the versions. The MCMC, the mode search and Smets and Wouters were not timed under 1.13.6. Estimation at
    orders 2 and 3 is new and has no timing against MATLAB yet.
  - **Merged into `main` on 2026-12-29** (the user's yes): the second to fifth batches of phase 6 (`followups-2027-01-06` to `-09`,
    one line of history, a fast-forward to `5b67ffd`); `main` pushed to the fork and the four branches deleted on the Mac mini,
    the Mac Pro and the fork.
  **Sixth batch of phase 6** (2026-12-29/30, branch `followups-2027-01-10`: the online filter (E13b), the posterior analyses at orders 2
  and 3, the analytic derivatives of the moments of GMM at orders 2 and 3 (E11b), SolvOpt with an analytic gradient, the samplers
  `hssmc`, `dsmh` and `dime_mcmc`, the OccBin likelihoods in the tails of the priors, the simulation at order 3 in deviations),
  **tested on the Mac Pro and on the Mac mini under Julia 1.13.6**: at the user's request all the computing of this batch, the agents'
  and the lead's, ran first on the Mac Pro, and the fixtures of the six new parity folders are from its MATLAB (R2025b, x86_64). Not run:
  the Mac mini under Julia 1.12.5 (the user's choice of 2026-12-30: the 1.13.6 suite only).
  - Inspection (the lead's runs): the five patches stacked in one copy (conflicts where two agents edited the sampler dispatch and the
    same checks of `particle_filters`, resolved by hand); each new test file and every existing one a patch touches run on the Mac Pro
    under Julia 1.13.2 with each preprocessor, the new ones with `--check-bounds=yes` too: all pass. The MATLAB fixture scripts
    (`make_fixtures.m`, and `make_behaviour.m` where there is one) of the five new folders with fixtures of their own rerun into empty
    folders: the text fixtures of `solvopt_gradient` and the order-1 and order-2 ones of the others are reproduced exactly;
    the order-3 ones move in the last digits in `online_filter` (the agent: 1.5e-14) and `posterior_order23` (1e-14), and by up to 4.4e-8 in the
    fixtures and 1.8e-7 in a search trace of `mom_analytic23` (MATLAB's order 3 does not repeat itself, and the script evaluates at
    points that move with it); the `.mat` fixtures differ in their bytes. So `posterior_order23`, `mom_analytic23`, `solvopt_gradient`
    and `smc_samplers` were also run against the rerun fixtures: the same counts, all pass. Not rerun by the lead: the noise scripts
    (`make_noise.m` and the like), the fixtures of `occbin_pkf_tails`, the comparison of `clouds.mat` by content.
  - Mac Pro, Julia 1.13.2 (`Pkg.test`, without bounds checking), full suite at `c26746c`: "Testing Dynare tests passed" with the pinned
    preprocessor and with the 7.2 build, 145 test sets each.
  - Mac Pro, Julia 1.10.12, every file of the suite run separately with bounds checking at `c26746c`: no file fails, 145 test sets,
    with each preprocessor.
  - Against the fifth batch: six new test sets (the online filter 628; the posterior analyses at orders 2 and 3 328 + 1 broken, 338 + 1
    with the 7.2 build; the derivatives of the moments at orders 2 and 3 1024; SolvOpt with a gradient 4005, 4162 with the 7.2 build;
    the SMC samplers 583; the tails of the priors 10) and counts changed by the batch: the slice sampler 594 to 590 (four refusals of
    samplers that now exist), `analytic_derivation` 488 to 489, `mom_analytic` 635 to 634 (refusals replaced by what MATLAB does).
  - The simulation at order 3 in deviations (`664127f`, after that full suite): the thirteen test files that simulate (`posterior_order23`,
    `stoch_simul`, `gmm_smm`, `irf_matching`, `particle_filters`, `planner_objective`, `no_lags`, `online_filter`, `varexo_det_order2`,
    `mom_analytic23`, `small_commands`, `forecast`, `small_commands2`) at `ef84e13` on the Mac Pro under Julia 1.13.2 and 1.10.12 with
    each preprocessor: all pass, `posterior_order23` 333 (343 with the 7.2 build) with no broken check, the other counts as in the
    full suite. The full suite was not run again at that commit.
  - Speed: nothing timed; the batch doesn't change the linear or OccBin likelihood code that `benchmark/RESULTS.md` times. The new
    samplers evaluate their particles in parallel and have no timing against MATLAB yet.
  - After that: upstream's SMC experiment removed (`da0693d`, with `prior_draw!` put back in `143ca95`: `test/parity/prior_bounds` uses
    it, and the Mac mini's first full suite stopped there; the lead's check after the removal had run four estimation files only), and
    `dime_mcmc` with its Jacobian (`3cbe317`; Decisions pending for both).
  - **Mac mini, Julia 1.13.6** (`Pkg.test`, without bounds checking), full suite in a clean copy of `143ca95`: "Testing Dynare tests
    passed" with the pinned preprocessor and with the 7.2 build, 145 test sets each. The six new test files pass on arm64 against the
    fixtures of x86_64 MATLAB. Against the Mac Pro under Julia 1.13.2: the known differences between the set-ups (the sweep 118 + 6
    broken, GMM and SMM, IRF matching, cmaes, csminwel, the parameter derivatives, the planner objective, `model_info`, perfect
    foresight, SolvOpt, `stoch_simul`), and `posterior_order23` 333 (343) with no broken check, as on the Mac Pro since `664127f`.
  - `dime_mcmc` with its Jacobian, `test/parity/smc_samplers` at `3cbe317`: 601 checks on the Mac Pro under Julia 1.13.2 (without and
    with bounds checking, and with the 7.2 build; before the commit, in the lead's copy) and under Julia 1.10.12, and on the Mac mini
    under Julia 1.13.6. `make_fixtures.m` rerun by the lead into an empty folder: every text fixture reproduced exactly. The full
    suites were not run again at that commit: the change is in `dime.jl`, which only this test file reaches.
  - **Merged into `main` on 2026-12-30** (the user's yes): a fast-forward to `332bc17`; `main` pushed to the fork and the branch deleted
    on the Mac mini, the Mac Pro and the fork.
  - Not applied, waiting for the user: the power of the model's functions (`model_power`, an agent's prototype: on the Mac Pro no test
    count changes and the integer powers no longer depend on a fused multiply-add; not run on arm64; Decisions pending).
- Phase 6, the rest: identification, sensitivity, method of moments, model comparison, BVAR,
  Markov switching, heterogeneity, VAR/PAC models, LaTeX output.
  **Survey of 2026-12-28** (agent's survey, read by the lead; MATLAB runs on the stock files, Mac mini; no fixture and no
  tolerance was measured by it):
  - *What `estimation` still refuses:* `analytic_derivation` (done since, E8), `heteroskedastic_filter` (done since, E1), `dsge_var` (done since, E5b), the other posterior samplers
    (`posterior_sampling_method`, `posterior_sampler_options`), particle filters and `order > 1`, the MCMC restart options
    (`mh_initialize_from_previous_mcmc*`, ...), recursive estimation (`nobs = [a:b]`), `endogenous_prior`,
    `conditional_likelihood`, `fast_kalman_filter`, `additional_optimizer_steps`, `silent_optimizer`, `cova_compute`,
    `xls_sheet`/`xls_range`, `dirname`, `consider_only_observed`, `selected_variables_only`, `huge_number` (52 of the manual's 124
    option names are not in the dictionary of options, some deprecated or synonyms). (2026-12-28, E12: the MCMC restart options, recursive
    estimation, `endogenous_prior`, `additional_optimizer_steps`, `silent_optimizer`, `cova_compute`, `dirname`, `consider_only_observed`,
    `selected_variables_only` and `huge_number` are done since.)
  - *A shared prerequisite:* the derivatives with respect to the parameters (`+identification/get_perturbation_params_derivs.m`,
    1612 lines), for identification, `analytic_derivation` (estimation and `osr`) and the analytic standard errors of the method
    of moments. Both binaries write `DynamicParamsDerivs.jl`/`StaticParamsDerivs.jl` (the 7.2 build only when the file asks).
  - *Preprocessor:* invalid JSON from both binaries for `matched_irfs` (#450, also on the installed `rbc_irf_matching.mod`) and
    `shock_paths` (#409, repaired 2026-12-28; the pinned build doesn't know the block), and for `model_comparison` (#625, repaired 2026-12-28). Both abort on
    heterogeneity models with `language=julia` (an assertion in the Julia writer). For `var_model`, `var_expectation_model` and
    `pac_model` the Julia output lacks the structure MATLAB's driver gets (`M_.var`, `M_.pac`, `varmatrices.m`). With
    `language=julia` no `.tex` file of the model is written; a second run in MATLAB mode writes them. The BVAR commands' number of
    lags and identification scheme are not in the JSON either (found by the BVAR port: read from MATLAB's driver).
  - *No `.m` source to port from:* MS-SBVAR (`ms_sbvar_command_line`, C/C++ not in the install; a file with these commands
    stopped Dynare.jl with `UndefVarError: assemble_lead_lag_incidence_0`) and the eight compute MEX of heterogeneity.
  - *Sizes (lines of MATLAB):* identification 6699 (+ `pruned_SS` 2140), GSA 6239 (needs a Sobol sequence, MEX `qmc_sequence`),
    method of moments 3122 (default optimizer `lsqnonlin`, of a MathWorks toolbox), nonlinear filters 2438, PAC 1635 + 290,
    heterogeneity 3335, MS-SBVAR 4494, BVAR 865, LaTeX 703, `model_diagnostics` 488, `model_info` 350, slice samplers 453 + 215,
    `model_comparison` 180.
  - *Commands of the manual without a row in the table above* (to add as they are done): `write_latex_definitions`,
    `write_latex_parameter_table`, `write_latex_prior_table`, `collect_latex_files`, `prior_function`, `posterior_function`,
    `prior`, `search`, `internals`, `dplot`, `set_dynare_threads`, `send_*_to_workspace`, `dynare_version`, `estimation_info`,
    `clean_current_folder`; the reporting toolbox and `dseries` (MATLAB objects).
  **Order of work** (lead, 2026-12-28; each step with its parity test; "E" serves estimation):
  1. Done 2026-12-28: `model_comparison` (E2), models without lags (found on the way), BVAR (E5), `heteroskedastic_shocks` (E1, with the
     OccBin PKF), the LaTeX commands (L1), `model_info`/`model_diagnostics` (S1), the small commands (S2), the parameter derivatives at
     order 1 (I0).
  2. In hand: BVAR (E5), `heteroskedastic_shocks`/`heteroskedastic_filter` with a check of OccBin (E1), the slice sampler and the
     sampler options (E4), the parameter derivatives at order 1 (I0), the LaTeX commands (L1), `model_info`/`model_diagnostics`
     (S1), the small commands `rplot`, `dynatype`, `dynasave`, save/load of parameters (S2).
     Done 2026-12-28, second batch: the slice sampler and the sampler options (E4), `data(file=)` and `init2shocks` (E3),
     `perfect_foresight_controlled_paths` (P1), IRF matching (E6, E7).
     Done 2026-12-28, third batch: `analytic_derivation` in `estimation` and `osr` (E8); GMM and SMM (E9, E10); DSGE-VAR (E5b); identification at order 1, at one point (I1, I2).
     Done 2026-12-28, fourth batch: the `shock_paths` block (P2); more options of `estimation`, with recursive estimation (E12); the identification strength, the Monte Carlo sample and the figures at order 1 (I3).
  3. Done 2026-12-29, fifth batch: identification at orders 2 and 3 (I4); the nonlinear filters, `estimation` at orders 2 and 3 (E13); the analytic derivatives of the moments of GMM at order 1 (E11).
     Done 2026-12-29, sixth batch: the online filter (E13b); `bayesian_irf` and `moments_varendo` at orders 2 and 3 (E13); the analytic derivatives of the moments of GMM at orders 2 and 3 (E11b);
     SolvOpt with an analytic gradient; the `hssmc`, `dsmh` and `dime_mcmc` samplers (E4); the cause of the PKF's gap in the tails of wide priors.
     Next: GSA (G1 to G3; the default sample is a Sobol sequence: the user's decision of step 4).
  4. Need the user's decision: the Julia form of MATLAB user functions and objects (`posterior_function(function=)`, IRF
     transformation files, `data(series=)`, `database`); a Sobol sequence and a least-squares optimizer (new dependencies or
     ports); whether heterogeneity, MS-SBVAR and VAR/PAC are wanted (the first and perhaps the last need a preprocessor patch,
     so the local binary).

**Alongside**
- `Pkg.test()` fully green since 2026-12-21 on the M4 (Julia 1.12.5, 4 threads: "Testing Dynare
  tests passed", 46 test sets and the example models). The sparse-grid error that stopped it
  since the baseline (BASELINE.md Error A) had three layers: `NonlinearSolver_solve!` passed
  views to NonlinearSolve, whose function wrappers (SciMLBase 3, FunctionWrappersWrappers) are
  built for the concrete types of `u0` and `p` and don't accept the plain vectors the solver
  then uses; `test/models/global/irbc_irr.mod` unpacked three values from
  `sparsegridapproximation`, which returns two; and behind those, with more than one Julia
  thread, Tasmanian's OpenMP runtime crashed (segmentation fault in libomp) when several Julia
  tasks called the library at the same time in repeated rounds (reproduced with a script that
  uses Tasmanian only; no environment setting avoids it). The sparse-grid code now takes a lock
  around its Tasmanian calls (the nonlinear solves stay parallel) and gives each task its own
  Jacobian and residual arrays (they were shared). The four runs of `test_sparsegrids.jl` use
  `stoponerror` (three of them only printed their failure). Not compared with any reference:
  the sparse-grid results themselves, threaded against single-threaded. Other `.mod` files of
  `test/models/global` with the three-value unpacking are run by no test; the last run of the
  test passes `SOLVER="PATHSolver"` to a model that doesn't read it.
- Tests on Julia 1.10, the compat floor: run 2026-12-21 on the Mac Pro (x86_64, Julia 1.10.12,
  4 threads, `49549af`). Julia 1.10 doesn't read `[sources]`: the four forks are added by `url`
  and `rev` to a temporary environment in which Dynare.jl is `Pkg.develop`ed, and every file of
  `test/runtests.jl` is run separately. 40 of 45 files pass with the counts of Julia 1.13 on that
  machine. The others: a `LAPACKException` from the inverse of a zero covariance in
  `mh_marginal_density` (Julia 1.10 raises it for a singular triangular matrix; fixed, it is
  handled like the `SingularException` of later versions; it broke one MCMC parity check and
  the `mh_tune_jscale` replay); two third-order rules of the DSGE_mod sweep at 2.5e-9 and 1.1e-9
  (9.7e-11 and 4.4e-10 with Julia 1.13 on the same machine) and the end point of the OccBin
  mode search (1692.77 against MATLAB's 1693.55 and 1696.16 with Julia 1.12 and 1.13), both
  `@test_broken` on Julia 1.10 on x86_64 only; and the sparse-grid test, fixed since. Julia 1.13
  on the same machine and commit: every parity suite passes. Rerun at `bbec544` with these changes: all 45 files pass under Julia 1.10.12 (47 test sets, the sparse-grid runs included).

## Decision-rule sweep over the DSGE_mod models (2026-12-21)

`test/parity/dsge_mod_sweep/` (README with a status row for each of the 68 files): every model of
`test/models/DSGE_mod/` reduced mechanically to its declarations, parameters, model, steady state
and shocks, with `stoch_simul` at orders 1, 2 and 3; steady state and decision rules compared
with MATLAB Dynare 7.2 (fixtures from the Mac Pro, x86_64, MATLAB R2025b; tolerance 1e-9).

- 54 models are comparable (14 are not: an external `_steadystate.m`, `discretionary_policy`, no
  shocks). Of 116 cases, 105 pass and 11 are `@test_broken` (97 and 19 before the
  exogenous-steady-state fix); 12 more are not compared because MATLAB failed or stored no rule.
- Bugs it found and fixed, in the user's fork of KOrderPerturbations (branch `sweep-fixes`,
  0.1.4-DEV): `make_gsk!` overflowed its work vector at order 2 with many forward-looking
  variables (Andreasen 2012, 82 of them); the third derivatives of the model were a dense
  `n x nc^3` array (11 GB for that model) and can now be sparse; a workspace built for order 3
  sized its second-order arrays for order 3 (74 GB reserved, now 370 MiB).
- Bugs it found outside the perturbation code: **Dynare.jl ignored the values `initval` gives
  to exogenous variables** in `stoch_simul`, the estimation and the OccBin filters (four models:
  Solow_growth_rate_changes, Ramsey_Cass_Koopmans, Solow_nonstationary, Gali_2015 chapter 5
  commitment ZLB), fixed 2026-12-21 (Known discrepancies); **the `notmpterms` default** (decided 2026-12-22: it stays, see Decisions; branch `tmpterms-default`,
  commit `e76053c`, not merged). Measured 2026-12-21 on the M4, first `dynare()` call of a fresh
  process: Andreasen (2012) at order 2 takes 1141 s without temporary terms and 4.4 s with them,
  at order 3 more than 1200 s against 16 s; fs2000 and SW2007 take the same either way; the
  `stoch_simul` suite 23 s against 2 min 51 s. Upstream switched them off in 2024, six days after
  the sparse-grid work, whose block functions can't use them (probable reason, not stated).
  MATLAB uses them. What the branch showed: (a) the `BoundsError` that blocked it came from the
  generated functions being module globals (those of the last `.mod` file run), so a context used
  after another model has run evaluates the other model's functions, with or without temporary
  terms; the branch makes `stoch_simul` reload its own (`ensure_model_functions!`), other
  commands are not guarded yet. (b) Results change in the last bits and the mode searches
  amplify that differently on each platform. M4, Julia 1.12: `Pkg.test()` passes (NKM PKF newrat
  1036 evaluations instead of 4169, ending at 1695.85 instead of 1696.16; MATLAB 1693.55).
  Mac Pro, Julia 1.13: `Pkg.test()` **fails** in `fs2000_likelihood` (the mode of fs2000_rho005
  from the `estimation` command ends 0.017 and 0.015 sd from MATLAB's for two parameters,
  tolerance 0.01), while the same files run one by one in a fresh environment (other versions of
  the dependencies) all pass. Mac Pro, Julia 1.10: two `@test_broken` that are specific to that
  platform pass unexpectedly (the OccBin mode search, Jermann (1998) at order 3). (c) The global
  methods need `notmpterms` (the branch raises a clear error). (d) One check of
  `test_occbin_pkf.jl` on three ill-conditioned draws passes or fails by rounding, and the branch
  replaces its criterion (a bound of 4 times MATLAB's own sensitivity, chosen after seeing the
  data: for the user to accept or not; superseded on 2026-12-22 by the measured-noise criterion,
  which checks the three draws one by one). The lead's recommendation: keep `notmpterms` as the
  default for now (`usetmpterms` is there for large models), and bring the guard of (a) into
  the main branch on its own. Andreasen at orders 2 and 3 is skipped by the sweep test because
  of the compile time (it runs on the branch: order 2 within 1.7e-10).
- **Garcia-Cicco et al. (2010) at order 3 under Julia 1.13 on arm64 (2026-12-29): `@test_broken` on that set-up.** 1.6e-8 from the
  fixture (`ghx` 1.4e-9), where Julia 1.12.5 on the same machine gives 1.3e-10; outside MATLAB's measured noise, and the case may not
  be listed as ill conditioned. Localised (`test/parity/dsge_mod_sweep/README.md`): Julia 1.13.6 rounds `x^(-3)` 0.7 ulp off on arm64
  (checked by the lead: 4569.4272042679149 against the correctly rounded 4569.4272042679158 of Julia 1.12.5 and libm), two entries
  of the Jacobian move by 1 and 2 ulp, and the QZ iteration of the order-3 first order then gives the other of its two outcomes. That
  outcome is the accurate one (an agent's measurement: `ghx` 7.5e-12 from the exact solution, Julia 1.12.5's and MATLAB's fixture
  both 1.4e-9): the case passed by sharing MATLAB's rounding error. Open: scaling the pencil in `korder_first_order` (accurate on
  every set-up, 1.4e-9 from MATLAB everywhere) or a correctly rounded power in `get_power_deriv` (MATLAB's outcome again); the
  user's choice between nearer to MATLAB and nearer to the exact solution (Decisions pending). The rounding of `^` on arm64 under
  Julia 1.13 can move the last bit of any model derivative with an integer power.
- Four models are ill conditioned and can't meet 1e-9: Caldara et al. (2012), Garcia-Cicco et
  al. (2010), Andreasen at order 3 and Kiyotaki-Moore (1997) differ from MATLAB by about as much
  as MATLAB on arm64 differs from MATLAB on x86_64 (measured: 1e-8 for the first three; Kiyotaki
  and Moore's model has a condition number of 7e13). Their moves were measured on 2026-12-22
  (measured-noise criterion, see Decisions): only Kiyotaki-Moore at orders 1 and 2 is inside
  MATLAB's measured noise; the others stay `@test_broken` with the gaps.
- **MATLAB's order-3 solution does not repeat itself bit for bit** (found 2026-12-22; M4, MATLAB
  R2026a, Dynare 7.2-arm64). The same `resol` call at the same parameters, in one session, gives
  decision rules that differ by up to 8.2e-8 (Caldara et al., `ghxxx`, absolute), 3.7e-9
  (Garcia-Cicco et al.), 3.2e-9 (Andreasen) and 1.5e-11 (Guerrieri-Iacoviello). Kiyotaki-Moore
  repeats exactly, and orders 1 and 2 repeat exactly for all five. One `k_order_perturbation`
  thread and `maxNumCompThreads(1)` don't make it repeat. So an order-3 fixture is one draw of a
  non-repeatable computation, and part of the order-3 gaps of the sweep (Caldara 3.0e-8,
  Garcia-Cicco 5.5e-8 in `ghxxu`, Andreasen 5.3e-9) is of the size of MATLAB's own spread.
- **Caldara et al. (2012) and MATLAB's measured noise** (2026-12-22, moves measured on the Mac Pro, see Decisions):
  orders 1 and 2 are outside it on the M4 (a gap of 8.5e-9 in one `ghx` entry whose move is 1.5e-10, bound 2.7e-9)
  and just inside on the Mac Pro; `@test_broken` at orders 1 and 2 (diagnosed as rounding, next entry). Order 3
  passes the plain tolerance since 2026-12-23 (next entry).
  Kiyotaki-Moore's moves are so large (up to 68 times |MATLAB|) that its bound is nearly empty:
  passing there says little. Guerrieri-Iacoviello passes in the same trial (order 3 on the fixture
  base, plain gap 3.5e-10).
- **Stability radius of the first-order solver: fixed** (2026-12-23, `test/parity/qz_criterium`, found by the sweep
  diagnosis). MATLAB's `mjdgges` counts an eigenvalue as stable when its modulus is below `qz_criterium` (default
  1 + 1e-6); LinearRationalExpectations passed `qz_criterium` to FastLapackInterface's `id` selection, which compares
  the squared modulus, so Dynare.jl's radius was sqrt(1 + 1e-6) = 1 + 5e-7 and a root in between was stable for MATLAB
  and explosive for Dynare.jl (`qz_in`: `rho = 1 + 7.5e-7`; with `qz_criterium = 1.001`, `rho = 1.0007`). Fixed in the
  LinearRationalExpectations fork (`d29f3cc`, pinned in `[sources]`): `solve!` passes the square. The `check` command
  already counted with the modulus. The Lyapunov solver's unit-root test (reviewed 2026-12-23, `test/parity/unit_root_moments`): MATLAB's
  `lyapunov_symm.m` counts an eigenvalue as a unit root when its modulus is above `2 - qz_criterium`
  (`1 - 1e-6` by default in `stoch_simul`); `extended_lyapd!` selects the squared modulus above `1 - 1e-6`, a
  radius of `1 - 5e-7`, and its row solver re-tested the diagonal with other formulas (a signed `A[i, i] > 1 -
  1e-6`; `a^2 + b c` for a 2 x 2 block, whose squared modulus is `a^2 - b c`). Run on the base version
  (2026-12-23, by running it on 4 x 4 and 5 x 5 matrices built as in the new testset of `test/extended_lyapunov_test.jl`): a root at -1 and a complex
  pair on the unit circle were ordered first but not flagged as trends, and `Σ` was finite and wrong
  (residuals 8.1 and 15.7); a root at `1 - 7.5e-7` was flagged but not ordered first, and `Σ` was NaN
  everywhere. The theoretical moments now use the new `lyapunov_symm!` (fork commit `61a0029`, pinned in `[sources]`) with MATLAB's threshold (`ur_edge_in`: a
  root at `1 - 7.5e-7` is a unit root; `ur_qz_in`: 0.9995 with `qz_criterium = 1.001`). In `extended_lyapd!`
  the trends are now the roots the ordering selected (`sdim`), so its two tests agree; its radius
  (`1 - 5e-7`, the squared-modulus slip) is **not** changed: the moments no longer go through it. A root of
  modulus in (`1 - 1e-6`, `1 - 5e-7`) used to be skipped as a trend (NaN) and is now solved as stationary
  there; no Dynare.jl test sits at that edge. It is still used by `compute_variance!` (the stationarity check and the initial
  variance of `calib_smoother` with `lik_init = 1`); there MATLAB's `qz_criterium` is `1 - 1e-6`
  (`select_qz_criterium_value.m`), so `lyapunov_symm` counts no root as a unit root and a root at 1 gives a
  singular solve, while Dynare.jl raises "models with unit roots (diffuse filter) are not supported yet" for
  a root above `1 - 5e-7`: not reviewed beyond that, not changed.
- **The DSGE_mod sweep's ill-conditioned cases, diagnosed** (2026-12-23, M4; `test/parity/dsge_mod_sweep/diagnose/`, README there and in the sweep README). **Order 3 was an algorithm difference, fixed:**
  MATLAB's order-3 decision rule (and any with `k_order_solver`) is built on the first order of the
  `k_order_perturbation` MEX (Dynare++ `FirstOrder::solve`: the static variables stay in the QZ pencil),
  not on `dyn_first_order_solver.m`'s (static variables removed by a QR first, as in
  LinearRationalExpectations). `KOrderPerturbations.korder_first_order` ports it (in the fork since 2026-12-23, `src/KOrderFirstOrder.jl`; in Dynare.jl's `src/korder_first_order.jl` until then, now the adapter that calls it; from the 7.2 C++ source, not installed;
  validated against the MEX's output: `ghx` within 7.5e-14, 1.4e-12, 3.8e-11 on Caldara, Garcia-Cicco and
  Kiyotaki-Moore) and is used when `order >= 3` or `k_order_solver`. Fed MATLAB's order-3 first order,
  KOrderPerturbations reproduces MATLAB's order-3 fields to 9.4e-14 (Caldara) and 9.5e-10 (Garcia-Cicco).
  Caldara (7.6e-13) and Garcia-Cicco (1.3e-10) now pass at order 3; Kiyotaki-Moore's first-order fields at
  order 3 pass, its higher-order fields stay broken (conditioning: with MATLAB's own first order fed in,
  `ghxx` is 5.5e-2 from MATLAB's, and MATLAB's own `ghxx` at orders 2 and 3 differ by 0.49).
  **Caldara et al. at orders 1 and 2 is rounding** (`@test_broken`): the gap is born in the static-elimination
  QR, where the `s` equation's Jacobian row (1.3e8) is mixed into the dynamic rows (Julia vs MATLAB there:
  1.2e-8 absolute = eps x 1.3e8); MATLAB's pencil fed to Julia's QZ gives MATLAB's result to 1.3e-14. The
  problem is well conditioned (componentwise 5.6e-14), but every solver lands at the QR's rounding: MATLAB is
  5.2e-9 (arm64) and 1.9e-9 (x86_64) from the exact (256-bit) solution, Julia 1.1e-8. Row equilibration would
  give Dynare.jl the exact solution (2.5e-13) but not MATLAB's: not done. Order 2 is inherited (MATLAB's first
  order fed to KOrderPerturbations: `ghxx` to 3.4e-14). Also measured: MATLAB's own `ghx` of Garcia-Cicco moves
  by 9.7e-9 between its order-1 and order-2 runs, whose Jacobians differ by 1 ulp in 7 entries (the
  measured move of `ghx` at order 1 is 1.9e-8). Garcia-Cicco's remaining order-3 gap (9.5e-10 in `ghxxx`
  against M4 MATLAB, with MATLAB's first order and derivatives fed in) is born in the order-3 step, 100
  times MATLAB's call-to-call spread; not localised. The MEX's first order repeats bit for bit; its higher
  orders vary from call to call by up to 9e-12 relative.
  **Lead's note:** the solver was moved into the KOrderPerturbations fork on 2026-12-23 (`korder_first_order(jacobian, static, pred, both, fwrd; qz_criterium)`, `src/KOrderFirstOrder.jl`, fork commit `e7622cc`, pinned in `[sources]`; with a test on the package's Burnside (1998) and 3-state RBC models that needs no MATLAB); Dynare.jl's `src/korder_first_order.jl` is a thin adapter. The move changes no number: on Caldara et al. (2012), Garcia-Cicco et al. (2010) and Kiyotaki and Moore (1997) at order 3 the old and the new code give `isequal` `g1`, `gs1`, `hs1`, `gns1`, `hns1` (agent's comparison, M4). The package's own `Pkg.test()` resolves the registered QuasiTriangular, not the fork, and then fails in `test_order3.jl` (`ldiv!` not defined in `GeneralizedSylvesterSolver`); with the QuasiTriangular fork its tests pass (55 of 55). Since 2026-12-23 the fork has `test/run_with_forks.jl` (commit `7bee199`), which builds a temporary environment with the QuasiTriangular fork and runs the package's tests (`julia test/run_with_forks.jl`, 55 pass on the M4, Julia 1.12, run by the lead). A `[sources]` entry for QuasiTriangular was tried first, in `test/Project.toml` and in the package's `Project.toml` (`[extras]`): `Pkg.test` records the fork's address and still installs the registered code. The script is a test helper only: Dynare.jl's pin stays at `e7622cc`. Not matched: MATLAB's error code 9 when the k-order solve fails, `dr.eigval` under the k-order solver, and that MATLAB keeps `options_.k_order_solver` set for later commands of the same `.mod` file (Dynare.jl's trigger is per command). The kurtosis of Caldara et al. in `stoch_simul/test_stoch_simul.jl` (broken on x86_64) is probably the same first-order rounding (conjecture, not checked).
- Time of the solver after compilation (M4): Andreasen (134 variables) 7.6 ms at order 2 and
  24 ms at order 3; the smaller models under 3 ms. The time of a first run is compilation of
  the generated derivatives.

## Survey of the DSGE_mod models (2026-12-20)

`test/models/DSGE_mod_survey/` (README, `survey.csv`): each of the 68 `.mod` files of
`test/models/DSGE_mod/` run in Dynare.jl on the Mac Pro, 2 minutes each. "Runs" means no error was
raised; no numbers were compared with MATLAB.

- 3 run to the end; 10 more fail only at inline MATLAB code; 55 need work in Dynare.jl. All 68 pass
  the pinned preprocessor. No `estimation` command ran in any of them.
- What stops them, ranked by models freed if inline MATLAB is skipped: `resid` (8),
  `write_latex_*` (7), an external `<model>_steadystate.m` file (7), `stoch_simul(order=2)` (4),
  a partial `steady_state_model` block (3), `discretionary_policy` (2), order 3 and 4 (2),
  `evaluate_planner_objective` (2), PATHSolver not loaded (2), `occbin_graph` (2), then single
  models (details in the README).
- Bugs it found (to fix in phase 2 and 4 unless marked):
  - `stoch_simul(order=2)` raises `UndefVarError: dynamicws` in every model (the order-2 branch
    of `compute_stoch_simul!` uses a variable that doesn't exist), and `stoch_simul(order=3)`
    silently returns the first-order result.
    (2026-12-20: both raised clear errors; 2026-12-21: both orders work, see the `stoch_simul` row.)
  - A failed steady-state solve is swallowed and surfaces as "Cannot convert an object of type
    Nothing to Float64". A partial `steady_state_model` block (and one that only sets
    parameters) is ignored, and an external `_steadystate.m` file is ignored without a message.
  - `perfect_foresight_solver` without a prior `steady` raises a `MethodError`.
  - (Fixed 2026-12-20 for `stoch_simul`: every option is read or raises an error.)
  - `stoch_simul` silently ignores options (`loglinear`, `hp_filter`, `pruning`,
    `k_order_solver`, `drop`, `simul_replic`, `contemporaneous_correlation`,
    `conditional_variance_decomposition`, `bandpass_filter`), and reads `nar` where the
    preprocessor writes `ar`; `steady(solve_algo)`, `perfect_foresight_solver(dynatol)` and
    `ramsey_model(instruments)` are ignored too.
  - `estimated_params` without a prior (Ireland 2004) raises a `MethodError`; `calib_smoother`
    fails with "vFstar is singular" on two models; a QZ failure in Collard (2001).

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
- **aarch64 (Apple silicon) only, fixed in a fork:** FastLapackInterface refuses Schur
  decompositions with a closure as `select` on aarch64. LinearRationalExpectations'
  `extended_lyapd!` passed one, so `stoch_simul` (order 1) failed when computing theoretical
  moments, and by inspection so does the estimation path (`src/estimation/estimation.jl:630`,
  `src/filters/kalman/kalman.jl:278`).
  - Fix: fork `hirothreading/LinearRationalExpectations.jl`, branch `aarch64-lyapd-select`
    (commits `fc57bbc`, `8476730`; version 0.5.8-DEV). It uses FastLapackInterface's preset `ed`
    ordering and raises the FastLapackInterface compat bound to 2.0.4, the first version
    with `ed`.
  - Caveat: FastLapackInterface stores the `ed`/`id` criterium in a global `Ref`
    (`SCHUR_CRITERIUM`). The PolynomialMatrixEquations GSD solver also sets it, with
    `qz_criterium`. Concurrent calls from several threads with different criteria could race.
    This doesn't matter today (single-threaded), but it does for threaded likelihood
    evaluation (CLAUDE.md §7). The alternative is an unsorted Schur form followed by
    LAPACK `trsen` reordering, which is thread-safe but allocates.
  - Verified: LRE's own tests pass on Julia 1.12.5. On 1.10.11, `extended_lyapunov_test.jl`
    and `variance_test.jl` pass when run directly; `Pkg.test()` there stops at the
    unrelated flaky test below. A mutation check (ordering removed) makes the new unit-root
    test fail. In Dynare.jl, example1 (3 `irf` tests), example2, example3report and
    cgg_ramsey now run. For example1 and example2, the theoretical variance matches
    an independent Kronecker Lyapunov solve to about 1e-15 and 1e-13 relative error.
  - Wired in `Project.toml` through `[sources]`: the fork's URL, pinned to commit `8476730`
    (pushed 2026-12-19). Verified from a clean clone: `Pkg.instantiate()` fetches the fork,
    the `Pkg.test()` sandbox uses it, and the per-unit test run gives 85 pass, 0 fail,
    1 error (sparse grids).
  - Limits of `[sources]`: it needs Julia >= 1.11 and only applies when Dynare.jl is the
    active project (or under `Pkg.test()`). Julia 1.10, and any environment that adds
    Dynare.jl as a dependency, still gets registered LRE 0.5.7, which fails on aarch64.
    To change the fork: push a new commit to the branch, then update `rev`.

- **OccBin smoother options, manual versus code (7.2):** the manual documents
  `smoother_max_check_ahead_periods`, `smoother_first_period_occbin_update`,
  `smoother_max_number_of_iterations` and `smoother_plot` as `occbin_setup` options, but
  `+occbin/setup.m` does not copy them, so MATLAB 7.2 silently ignores them (reported by the port,
  confirmed in `+occbin/setup.m`). Dynare.jl raises an error for them. The pinned preprocessor (jll
  7.0.0) rejects three of them (`smoother_first_period_occbin_update`,
  `smoother_max_number_of_iterations`, `smoother_plot`) with a syntax error; the 7.2 binary accepts them.
- **Estimation options last for one `estimation` command**: MATLAB's `options_` keep `presample`,
  `lik_init`, `nodisplay`, ... from one estimation command to the next in a `.mod` file; Dynare.jl
  starts each command from the defaults (`nodisplay` holds until the end of the model's run).
- **Results fixed while testing SW2007 (2026-12-20)**: the steady-state vectors were allocated
  uninitialised when no `initval` or `steady` set them, and the solver, started from that memory,
  failed at random (`stoch_simul` and `estimation` on SW2007); IRF tables are labelled by long
  names, which need not be unique (now the names are used when they aren't); the variance
  decomposition table 'in percent' printed shares. Still open: `stoch_simul` ignores `nograph`
  and other options it doesn't know (`StochSimulOptions`), against section 8 of CLAUDE.md;
  autocorrelations and the variance decomposition are displayed but not stored in the results.
- **`stoch_simul`, order 2: GeneralizedSylvesterSolver 0.2.1 failed with QuasiTriangular 0.2.1;
  fixed in a fork** (found and fixed 2026-12-20). QuasiTriangular exported its own `mul!`, `ldiv!`
  and `rdiv!` (new functions, not methods of LinearAlgebra's), so the three names were ambiguous
  in GeneralizedSylvesterSolver and in KroneckerTools, which use both packages
  (`UndefVarError: ldiv! not defined in GeneralizedSylvesterSolver`); QuasiTriangular's own test
  suite failed for the same reason (0 passed, 13 errored on `main`). Fix in the user's fork
  `hirothreading/QuasiTriangular.jl`, branch `linearalgebra-methods` (`369cc64`, then `4bec403` with the version number 0.2.2-DEV): the three
  functions extend LinearAlgebra's; the product of two quasi-triangular matrices no longer reads
  the entries below the subdiagonal of the second one; one ambiguous method (`Q1' * Q2'`)
  resolved. Its tests: 49 pass. Pinned in `Project.toml` `[sources]`; because `[sources]` only
  applies to packages listed in `[deps]` (checked on Julia 1.12), QuasiTriangular, until now an
  indirect dependency, is listed there with a `[compat]` entry. With the pin, on the committed
  tree: `test_stoch_simul.jl` 864 pass, 3 broken (order 3), the order-2 decision rules
  (`ghx` to `ghs2`, `g_0` to `g_2`) within 2.3e-13 of MATLAB on example1, example2 and
  caldara2012. Julia 1.10 cannot read `[sources]` (as for the other two forks).
- **`stoch_simul`, order 3: solved in a fork of KOrderPerturbations** (2026-12-21).
  `KOrderPerturbations.k_order_solution!` (0.1.2) handled the shock and sigma derivatives with the
  order-2 layout whatever the order and had no g_y,sigma,sigma or g_u,sigma,sigma terms (MATLAB's
  `ghxss`, `ghuss`); at order 3 it threw a `BoundsError`. The user's fork
  `hirothreading/KOrderPerturbations.jl`, branch `order3` (`56391cb`, version 0.1.3-DEV), adds
  `k_order_solution_3!` (new file `src/KOrderSolver3.jl`): Kamenik's Dynare++ algorithm, the one
  of Dynare 7.2's `k_order_perturbation` MEX (blocks g_yyy by a generalized Sylvester equation,
  g_yyu to g_uuu by linear solves, then the sigma blocks; optional third moments of the shocks).
  It was written from the algorithm, not from the C++ source (none is installed). Checked without
  MATLAB in the package's tests (34 pass): the closed-form solution of Burnside (1998) at orders 2
  and 3, and the third-order equilibrium conditions of an RBC model with 3 states and 2 correlated
  shocks (nested ForwardDiff). Against MATLAB: see the `stoch_simul` row. Not exercised by any
  test model: a nonzero right-hand side of the g_yy,sigma block (zero for mean-zero shocks).
  Pinned in `[sources]`; `KORDER_MAX_ORDER` in `src/stoch_simul.jl` is 3 when the loaded
  KOrderPerturbations defines `k_order_solution_3!`, so with the registered 0.1.2 `order=3`
  still raises a clear error.
- **`stoch_simul`, order 2 on fs2000: wrong decision rule, fixed in the QuasiTriangular fork**
  (found by the forecast tests and fixed 2026-12-21). `stoch_simul(order=2)` on fs2000 gave a
  `ghxx` with one entry of 1.9e13 and simulated paths that exploded after 3 periods. Cause:
  QuasiTriangular solved every 2x2 diagonal block of a quasi-triangular matrix by dividing by
  the block's subdiagonal element whatever its size (`ldiv!`, `rdiv!`, `I_plus_rA_ldiv_B!`,
  `I_plus_rA_plus_sB_ldiv_C!`); fs2000's zero eigenvalues give the generalized Sylvester
  equation of the order-2 solution a 2x2 block with eigenvalues of about 1e-8 and a tiny
  subdiagonal element, and all accuracy was lost (residual 1.9e13 against 7e-16 for a dense
  solve). example1, example2 and caldara2012 have no such block, so the parity test did not
  see it. Fix in the user's fork, branch `stable-2x2` (version 0.2.3-DEV): the blocks are
  solved with partial pivoting; its test has blocks with subdiagonal elements of 1e-17. fs2000
  and Smets-Wouters 2007 are now in stage 1 of `test/parity/stoch_simul` (decision rules at
  orders 1, 2, 3 and with `k_order_solver`): fs2000 within 1.9e-14 at order 2 and 3.5e-14 at
  order 3. **SW2007 is `model(linear)`**: at order 2 MATLAB and Dynare.jl both solve at order
  1 (ghx, ghu within 1.4e-13), and MATLAB's order 3 and `k_order_solver` fail on it (three
  parameters the file never sets are NaN, which its k-order MEX refuses), so **no medium-scale
  nonlinear model is compared or timed at orders 2 and 3 yet**. Not checked: whether
  GeneralizedSylvesterSolver has similar weaknesses elsewhere (complex blocks of the other
  matrix of the equation).
- **Likelihood: singularity check and fallback to the univariate filter** (found 2026-12-21 by
  the `mode_check` fixtures, ported the same day). MATLAB's kalman_filter.m stops when the
  forecast error variance is badly conditioned (`rcond < kalman_tol = 1e-10`) and
  dsge_likelihood.m (`use_univariate_filters_if_singularity_is_detected`) reruns the univariate
  filter. Dynare.jl's likelihood ran the multivariate filter through: on fs2000 at `gam` = 8, 9,
  10 (far from the mode) it returned -8.8e12 where MATLAB returns -3.9e6. Now
  `filter_loglikelihood!` (`src/estimation/likelihood.jl`) runs MATLAB's filters: `kalman_algo`
  0 to 4, `lik_init` 1 to 3 (3: the diffuse filters with `compute_Pinf_Pstar`), measurement
  errors (a correlated one goes into the state vector for the univariate filters), missing
  observations; filters in the KalmanFilterTools fork (branch `likelihood-singularity`,
  0.1.9-DEV: `kalman_likelihood(...; kalman_tol)`, `univariate_kalman_likelihood`,
  `kalman_filter_d_likelihood`, `univariate_kalman_filter_d_likelihood`).
  `test/parity/likelihood_filters` (fs2000 at the mode, the prior mean and the singular points,
  SW2007, the trend model; the log likelihood and every period's contribution): within 7.2e-10
  (at the singular points, values of about -4e6), SW2007 4.0e-12. The default path is
  bit-identical on fs2000 and SW2007 (the agent's measurement at the mode and the prior mean).
  **Cost**: the first version of the check (a LAPACK condition estimate in every period)
  added 42% (fs2000) and 14% (SW2007) to an evaluation of the linear likelihood; since fork
  `2d4227e` (branch `fast-conditioning-test`, 0.1.10-DEV) a rigorous lower bound of the
  reciprocal condition number from the Cholesky factor decides in almost every period and the
  cost is about 1% (`benchmark/RESULTS.md`), with bit-identical results. Wired into the `estimation` command the same day
  (`estimation` row). Not done:
  the estimation smoother with `lik_init = 3` (`diffuse_smoother_results` exists for it;
  done since). `lik_init` 4 and 5: done 2026-12-24. Two places
  where MATLAB's own code errors or double-counts (a switch to the univariate filter after
  multivariate diffuse periods; `H` added twice with a correlated measurement error after the
  univariate diffuse filter): Dynare.jl stores the diffuse contributions in the first column
  in the first case and follows MATLAB's arithmetic in the second.
- **Preprocessor 7.2: facts** (2026-12-22). (a) `DynarePreprocessor_jll` 7.0.0 is built from the
  tag `julia-7.0.0` of the preprocessor repository (`e4ba461`, 2025-07-03): master of July 2025
  plus six commits that exist only on that tag, eight months before Dynare 7.0 was released.
  No `julia-7.1` or `julia-7.2` tag exists and no later jll is registered. (b) The binary of
  the installed Dynare 7.2 (`<DYNARE_REF>/preprocessor/dynare-preprocessor`) accepts
  `language=julia json=compute` and writes the same generated Julia model functions for
  `example1.mod`, byte for byte. Differences on that model: no `model_info.NNZDerivatives`, no
  `DynamicParamsDerivs.jl`, `StaticParamsDerivs.jl` and their JSON files, and a `skewness` list
  in `shocks`. Dynare.jl stores `NNZDerivatives` and never reads it, and never loads the
  parameter-derivative files; with that one key made optional (trial in a scratch copy, not
  committed), `example1`, `example1pf` and `Smets_Wouters_2007_45.mod` run with the 7.2 binary.
  (c) JLLWrappers has no preference to override the path of an executable product; the ways
  to use another binary are an artifact override for the whole depot or a setting read by
  `src/DynarePreprocessor.jl`. (d) pydynare does not build the preprocessor: it is a Python
  port of it, and uses Homebrew's 7.2 binary as test oracle only. Its script for 6.5 gives the
  build recipe (meson, ninja, boost, bison >= 3.2, flex, a C++20 compiler with `std::jthread`).
  Its JSON readers list the cases where the 7.2 preprocessor itself writes invalid JSON (bare
  `Inf`, unquoted expression bounds in `estimated_params_bounds`, numbers as typed such as
  `.02`, and others; `DYNARE_BUGS.md` #100, #104, #231, #250, #303, #304, #409, #450, #620,
  #621, #625, #626, #863, #940): a 7.2 build does not remove those, Dynare.jl needs a tolerant
  reader for them.
- **Running with the Dynare 7.2 preprocessor binary** (2026-12-22, step 1 of the preprocessor
  route decided by the user). The environment variable `DYNARE_PREPROCESSOR` names a
  `dynare-preprocessor` executable, for example `<DYNARE_REF>/preprocessor/dynare-preprocessor`
  (`src/DynarePreprocessor.jl`; read at every call; unset: `DynarePreprocessor_jll`, pin and
  default unchanged; a path that is not an executable file is an error). The JSON of both
  binaries is read by a tolerant reader (`src/preprocessor_json.jl`). Tests:
  `test/test_preprocessor.jl`, and the checks that depend on the binary branch on
  `PP_STOCK_72` (`test/parity/preprocessor_binary.jl`). Rows of the command table that say the
  pinned preprocessor rejects an option hold for the default setting; what the 7.2 binary does
  with each is in the option table below ("Options: pinned build, 7.2 binary, Dynare.jl").
  Next step, open: a registered or self-built 7.2 preprocessor that keeps the Julia-only syntax,
  or dropping that syntax.
- **Preprocessor: the pinned build against the 7.2 binary** (2026-12-22; all 967 `.mod` files of
  `test/` preprocessed with both, `language=julia json=compute notmpterms`, as Dynare.jl calls it).
  - The generated Julia model functions (`model/julia/*.jl`) are byte-identical wherever both
    binaries write them (841 models).
  - Files: the 7.2 binary writes no `DynamicParamsDerivs.jl`, `StaticParamsDerivs.jl` (except for a model with
    `osr(analytic_derivation)`, where it writes both, with other contents than the pinned build: seen 2026-12-27),
    `params_derivs.json`, `static_params_derivs.json` (Dynare.jl reads none of them). For
    `extended_path` without `hybrid` (16 test cases accepted by both), the pinned build writes the
    second derivatives (`SparseDynamicG2!.jl`, `dynamic_g2_sparse_indices`) and 7.2 doesn't; the
    command doesn't need them (with `hybrid` both write them). Through the function API,
    `extended_path_simulation!(...; hybrid_order = 2)` on a model preprocessed by 7.2 without
    `hybrid` finds no second derivatives and adds no correction (not checked by a test).
  - `modfile.json`: 7.2 has no `model_info.NNZDerivatives` (stored by Dynare.jl, never read: now
    optional); 7.2 adds `skewness` to every `shocks` statement (a nonzero entry now raises "shocks:
    skew is not supported by Dynare.jl"); the `static_model_simple` of `planner_objective` has
    `dims`/`indices` instead of `nrows`/`ncols`/`row`/`col` (Dynare.jl doesn't read it). Every
    other statement and field is identical in the 841 files.
  - Preprocessing outcome: 33 files differ (lists in the agent's report, not kept). The 7.2 binary accepts:
    `endval_steady_nocheck`, `allow_nonfinite_values`, `preconditioner` and the `block_diagonal_lu_*`
    options, the `extended_path` options `integration`, `tree`, `number_of_quadrature_nodes`,
    `hybrid`, `dr = aim`, and more (option table below). It rejects what only the pinned build
    accepts, Julia-only commits of the `julia-7.0.0` tag of the preprocessor (git.dynare.org):
    `7d3a9984` "add nonstationary option to stoch_simul" (trend1, calib1, `*_jl_orig`),
    `1f183ba1` "allow undefined symbols in steady_state_model" (`test/models/example5`: "variable
    'psi' is undefined in the declaration of variable 'y'"), `e2025a38` "Julia: suppress check for
    all variables in steady_state_model" (a warning only, in 7.2), `e4ba4611` "Julia doesn't impose
    order in initval/endval blocks" (`test/models/example1pf/example1pf_endval`: "an 'initval'
    block cannot appear after an 'endval' block"), `801575c5` "remove param derivatives rpp gpp hp
    g3p" (files Dynare.jl doesn't read); `74b55841` is a build-system change. The 7.2 binary also
    rejects `perfect_foresight_solver` without `perfect_foresight_setup` (s17, which MATLAB rejects
    too) and the old option names the pinned build still knows (`iterstack_*`, `hp_ngrid`,
    `filter_use_relexation`, `keep_kalman_algo_if_singularity_is_detected`, `simul_algo`,
    `simul_seed`, `mom_*`, `dr_algo`, `unit_root_vars`, `infile`, `linear_decomposition`,
    `dynare_sensitivity`; inferred from the symbol names in the two binaries, not probed one by
    one): none is used by Dynare.jl's tests (grep of `src/` and `test/`).
  - The pinned build is older than Dynare 7.0 (it rejects `skew`, new in 7.0): its tag is master of
    July 2025 plus the six commits above.
- **The preprocessor writes invalid JSON** (both binaries, the same bytes): bare `Inf`
  (`mode_check_neighbourhood_size = Inf`, `dsge_var = inf`; DYNARE_BUGS.md #231), numbers as typed
  (`mh_jscale = .3`, `1.`; #620), expression bounds in `estimated_params_bounds` (`"lower_bound":
  (-0.5)`, #863), unquoted MATLAB names (`colormap = jet`, #304), unescaped backslashes in equation
  tags (`[name='$\Delta c$']`, #303; a tag whose backslashes all look like JSON escapes, such as
  `$\beta$`, is valid JSON and is read with a backspace: not repairable). `read_preprocessor_json` (`src/preprocessor_json.jl`) parses
  strictly first and repairs these cases only when that fails (the values are those of MATLAB's
  `driver.m`: `Inf`, `.3`, `(-0.5)` evaluated). Not repaired (the statements are unsupported):
  `subsamples` (#621),
  `markov_switching` (#940) (`evaluate_planner_objective` with options, #626, is repaired since 2026-12-27, and
  `model_comparison`, #625, `matched_irfs`, #450, and `shock_paths`, #409, since 2026-12-28); the error then says
  that the preprocessor wrote invalid JSON and names the file. `mh_jscale = .3` in a `.mod` file
  (common in published models) failed before this reader (JSON.jl 1.13.4, strict, rejects `.3`,
  `1.`, `01`, `Inf`, `(-0.5)`, `jet` and `"$\Delta$"`; checked 2026-12-22).
- **Preprocessor errors**: `dynare()` still returns `[]` when preprocessing fails, but it now prints
  and logs the preprocessor's own message (with line and columns; the preprocessor writes it on
  standard output) and the binary that ran; `Dynare.last_preprocessor_error()` returns it. A
  `DYNARE_PREPROCESSOR` that is not an executable file raises an error.
- **Stale generated files**: the preprocessor never deletes files of `<model>/model/julia/`. After
  a run with the pinned build, a run with the 7.2 binary in the same folder leaves
  `DynamicParamsDerivs.jl`, `StaticParamsDerivs.jl` (and for `extended_path` `SparseDynamicG2!.jl`)
  in place. Harmless today (Dynare.jl takes the sparsity of the derivatives from the JSON and never
  loads the parameter derivatives), and an older problem (`isfile_recent` doesn't compare times).
- **MATLAB R2026a ends some batch runs with a segmentation violation** (Mac mini, macOS 27.3;
  diagnosed 2026-12-22). It happens after the script has finished, when the interpreter thread
  exits (`_pthread_tsd_cleanup`), and only in runs that loaded one of Dynare's MEX files with
  a statically linked GNU OpenMP runtime (`perfect_foresight_problem`,
  `perfect_foresight_block_problem`, `sparse_hessian_times_B_kronecker_C`,
  `local_state_space_iteration_2`, `qmc_sequence`): perfect foresight and orders 2 and 3.
  Reproduced with `example1pf.mod` (three runs out of three); `example1.mod` at order 1, a call
  of `mjdgges` alone and MATLAB alone exit cleanly. The runtime registers a per-thread clean-up
  function; MATLAB unloads the MEX file before the thread ends, and the clean-up then jumps
  into unloaded code. `OMP_NUM_THREADS=1` and `clear mex` do not avoid it. Results and
  fixtures are written before it happens; the exit status is 137 and a
  `matlab_crash_dump.*` file is left in the home folder.
- **Steady-state Kalman filter (`riccati_tol`): MATLAB's default since 2026-12-22** (the user's
  decision; ported 2026-12-21). MATLAB's filters test the change of the gain in every period
  (`max(abs(K(:)-oldK)) > riccati_tol`, default 1e-6; only after the last missing observation;
  NaN skipped in the univariate filter) and run `kalman_filter_ss.m` or
  `univariate_kalman_filter_ss.m` from the period it converges. So MATLAB's default log
  likelihood differs from the full filter's by about 1e-6 where a switch happens (fs2000 at the
  prior mean, from period 172; not at its mode, and never on SW2007 within 230 periods).
  Where MATLAB applies it (read in Dynare 7.2): `dsge_likelihood.m` passes it to
  `kalman_filter.m`, `missing_observations_kalman_filter.m` and `univariate_kalman_filter.m`
  only, so the mode search, MCMC, `mode_check`, the Hessian and the log likelihood shown by the
  estimation all switch (in Dynare.jl they all go through `filter_loglikelihood!`). The diffuse
  filters, the smoothers, the OccBin PKF and IVF and `kalman_filter_fast.m` never switch, nor
  does the heteroskedastic filter (not ported); Dynare.jl's smoothers and OccBin filters don't
  read the option either. Ported in the KalmanFilterTools fork (branch `riccati-steady-state`,
  `da29db9`, 0.1.11-DEV: keywords `riccati_tol`, `steady_state_start`; pinned at `208d8b6`,
  0.1.12-DEV, since the fix below); the default of
  `LikelihoodOptions.riccati_tol` is 1e-6.
  **How to turn it off:** in a `.mod` file, MATLAB's own line `options_.riccati_tol = -1;` before
  `estimation` (the preprocessor passes it as a native statement; Dynare.jl recognises it, with
  any numeric expression, and it is the only `options_` assignment it recognises: the others
  still raise "Unrecognized statement"); in Julia, `Dynare.set_riccati_tol!(context, -1)`. It is
  not an option of `estimation`, in MATLAB either. A `verbatim` block is still ignored by
  Dynare.jl, so the line has no effect inside one.
  **Tests:** every fixture set made in MATLAB with `riccati_tol = -1` sets -1 the same way in its
  Julia test, and the fixtures made at MATLAB's default are compared with Dynare.jl's default.
  `small_commands` `ep_fs_remove` and `ep_fs_both` became real tests (gaps 6.3e-8 and 1.1e-9
  before, 3.5e-15 and 1.4e-15 now); `fs2000_likelihood` tests `loglik_default` (2.8e-12 or less)
  and the change the switch makes (1.004e-6 at the prior mean, -6.164e-8 at the calibration,
  as MATLAB). Dynare.jl's own fs2000 newrat search from the prior mean now ends at
  -1216.014765233 after 2303 evaluations (-1216.014767754 after 2467 before; MATLAB's
  estimation -1216.014768019), within the tolerance of 0.01 posterior standard deviation.
  `test/parity/likelihood_filters`: 1812 checks with MATLAB's default and looser tolerances
  (`make_fixtures_riccati.m`: within 7.2e-10 at the singular points and 4e-12 elsewhere, **the
  switch period equals MATLAB's in all 360 evaluations**), and since 2026-12-22
  `make_fixtures_riccati2.m`: `lik_init = 2` with the switch on fs2000 and SW2007 (multivariate
  and univariate, tolerances -1, 1e-6, 1e-4, SW2007 also 1e-3 and 1e-2) and `fs_lf_scaled.mod`
  (fs2000 with `gy_obs` times 1e7). At the regular points values and switch periods are MATLAB's
  (largest gaps 7.6e-12 on fs2000, 9.1e-12 on SW2007). That test set has 302 checks passing and
  78 `@test_broken`, each with its measured gap.
  - (Fixed 2026-12-22, KalmanFilterTools fork `208d8b6`, 0.1.12-DEV) **KalmanFilterTools'
    per-period univariate step blocked the switch.** In `kalman_likelihood`, a period whose
    forecast error variance had a reciprocal condition number below 1e-12 (KFT's own measure)
    was processed by a univariate step: no gain was computed and the switch test restarted.
    MATLAB's `kalman_filter.m` instead inverts F rescaled by its diagonal and tests the gain as
    usual. With F badly scaled in every period (`fs_lf_scaled`: `rcond(F)` 1.2e-15, rescaled
    0.09) Dynare.jl never switched where MATLAB does (periods 172, 170, 120): log likelihood gaps
    up to 5.6e-7. Now, with `kalman_tol`, every period that passes MATLAB's test gets the
    multivariate step from the Cholesky factor (the same step up to rounding); the univariate
    step stays only for a failed factorization, and without `kalman_tol` nothing changes. On
    `fs_lf_scaled` the multivariate filter agrees with MATLAB within 2.0e-11 (log likelihood) and
    5.7e-10 (contributions), with MATLAB's switch periods; the 8 checks are real tests.
  - **The remaining `@test_broken`, not caused by the switch** (the same gaps with
    `riccati_tol = -1`; cause not established):
    `fs_lf` with `lik_init = 2` at the singular fs2000 `gam` points (log likelihood -7e10 to
    -4e12; 1.3e-5 to 7.2e-5 relative, contributions 1.7e-4 to 4.4e-4; the switch periods agree,
    and at `lik_init = 1` these points agree within 7.2e-10); `fs_lf_scaled` at the `gam` points
    (3.4e-9 to 1.5e-8, contributions 3.9e-7 to 2.0e-6) and with `kalman_algo = 2` at the mode and
    the prior mean (contributions 1.4e-9 and 6.9e-9).
  Timings in `benchmark/RESULTS.md`: no gain at MATLAB's tolerance at the modes.
- **Random number streams: what the seed controls** (2026-12-22). Every run starts from seed 0
  and every `extended_path` command resets to seed 0, as MATLAB. Differences that remain:
  - *MCMC chain seeds.* MATLAB (posterior_sampler_initialization.m, lines 181-182 and 321-329)
    reseeds with the current seed before the initial values of several chains, then gives chain
    `j` the seed `seed + j`, so its MCMC draws don't depend on what was drawn earlier in the run.
    Dynare.jl draws the initial values from the generator as it is and seeds each chain with
    `Xoshiro(rand(rng, UInt64))` (`src/estimation/mcmc.jl`), so its chains depend on earlier
    draws of the run. They are still the same from run to run, and the same serially and in
    parallel (tested). Not changed: the draws can't equal MATLAB's in either case.
  - *csminwel* (`mode_compute = 4`) has its own generator, `MatlabTwister(0)`, created afresh at
    each call so that its "cliff" perturbation draws MATLAB's numbers at seed 0. MATLAB draws
    them from its global stream, wherever `set_dynare_seed` and earlier draws left it.
    `set_dynare_seed` does not affect Dynare.jl's csminwel.
  - *Random restarts of the steady-state and extended-path solvers* (when the residuals or the
    Jacobian are not finite at the start) draw from `MersenneTwister(1)` created at each call,
    not from the default generator as MATLAB's dynare_solve.m does.
  - *IVF solver restarts in threaded chains.* The inversion filter's solver draws its random
    search step from the generator of the task that evaluates the likelihood: in a threaded MCMC
    chain the chain's task, serially the main stream. A chain whose solver reaches that branch
    may draw differently serially and in parallel (the same from run to run for a given thread
    count). No test reaches it.
  - `Random.seed!` just before a `dynare(...)` call has no effect any more (the run reseeds):
    use `set_dynare_seed(n)` in the `.mod` file.
- **First-order solver: MATLAB's pencil layout and its 0/0 test (info 7)** (2026-12-21/22).
  LinearRationalExpectations 0.5.9-DEV (fork, branch `qz-zero-check`) makes the test of MATLAB's
  `mjdgges`: a real pair with `|alpha| <= 1e-6` and `|beta| <= 1e-6` raises
  `QZZeroEigenvalueException`, before the Blanchard-Kahn conditions; complex pairs are not tested
  (rule established by experiment with Dynare 7.2's `mjdgges` on hand-built pencils; its source
  is not installed). The estimation's objective returns code 7 with penalty 0.1
  (`dsge_likelihood.m`); `check` and `stoch_simul` raise the error. `qz_zero_threshold` is not
  wired (the option still raises an error). 0.5.10-DEV (branch `matlab-pencil`, pinned) builds
  the QZ pencil as `dyn_first_order_solver.m` does: state block purely backward then both,
  forward block both then purely forward, the current value of a variable with a lag and a lead
  in E (it was in D). D and E then equal MATLAB's to rounding: the package tests them against a
  pencil written by MATLAB's solver (1e-14) and `ghx`, `ghu` against MATLAB's (1e-12).
  Effects: Garcia-Cicco et al. (2010) passes at orders 1 and 2 of the DSGE_mod sweep on the M4 and
  on x86_64 (4.6e-11 and 7.1e-10 on the M4, from 1.3e-9 and 1.7e-8) and gets worse at order 3
  (1.6e-8 -> 5.5e-8, `@test_broken`, inside the band in which MATLAB on arm64 and on x86_64
  differ for this model); Jermann (1998) at order 3 passes on Julia 1.10/x86_64; `check` on fs2000
  at `alp = 0.8066` gives MATLAB's verdict (it raised the 0/0 error with the old layout);
  Caldara, Kiyotaki-Moore and Andreasen at order 3 are unchanged; NKM's OccBin mode search is
  unchanged to the last digit; 59 of 114 sweep gaps move at rounding level. Ordinary models are
  as stable as before (spread of the first-order solution when every parameter moves by 1e-13
  relative: SW2007 1.9e-12 and NKM 2.6e-12 in both layouts, Garcia-Cicco 8.3e-12 old and
  2.4e-11 new; the agent's measurement).
  **Two fs2000 `mode_check` grid points are not determined at the tolerance** (checked with the
  measured-noise criterion since 2026-12-22, see Decisions; `@test_broken` before) (`test/parity/estimation_options2`, `alp` = 0.68 and 0.74, where
  the steady state explodes: k = 2.2e4 and 5e5). Under rounding-level perturbations of the pencil
  of the size any backward-stable QZ allows, the root near 0.99 moves by 7.8e-7 at 0.68 and by
  8.7e-3 at 0.74, in either layout (the agent's measurement, 500 draws). At 0.74 the exact root
  (256-bit arithmetic) is 0.9945862 to 0.9945864: MATLAB (LAPACK 3.9.1 of its own) returns
  0.9945297, the old layout returned the exact root (by luck of the scaling, in OpenBLAS), and
  MATLAB's layout returns MATLAB's value on most inputs and 0.99446 or 0.99570 on others,
  depending on the last bits and on the LAPACK. Log posterior at that point (MATLAB 577.8745):
  577.8733 on the M4, 577.8786 on the Mac Pro with Julia 1.13, 506.82 with Julia 1.10. The static
  QR, the Jacobian and the solution step after the QZ were ruled out by feeding MATLAB's pencils
  to Julia's solver and Julia's to MATLAB's; the difference is in LAPACK's QZ. At 0.68 the gap
  is 2.4e-10 on the M4 and about 3e-8 on x86_64, inside the point's noise (3e-7). A column
  scaling of the pencil would make Dynare.jl accurate and quiet there, but not equal to MATLAB:
  not done. **Remaining discrepancy:** in a numerically singular pencil (fs2000 at `alp = 0.81`)
  the pairs below the rounding level differ from MATLAB's; the 0/0 test fires on both sides, on
  different pairs.
- **`varexo_det`: two MATLAB quirks kept** (2026-12-21, covered by fixtures in
  `test/parity/forecast`). A deterministic shock dated after the last row of `oo_.exo_det_simul`
  grows that matrix with zeros, not with the steady state (`make_ex_.m`; cases `det2_short`,
  `det2_noperiods`). `oo_.dr.exo_det_length` counts the deterministic shocks on stochastic
  exogenous variables too (pydynare's `DYNARE_BUGS.md` #80; case `det_xshock`). The rows of
  `PYDYNARE_TRIAGE.md` for #80, #368, #959 and #340 were written before this port: #80 is now reached and reproduced. #959 (2026-12-23, checked in MATLAB 7.2): `stoch_simul(order=3)`
  and `stoch_simul(order=1 or 2, k_order_solver)` on a varexo_det model, and `order=3` on a linear one
  (MATLAB falls back to order 1 but still calls `k_order_pert`), stop in `k_order_perturbation`
  ("Index exceeds the number of array elements. Index must not exceed 1.", then "k_order_pert was unable
  to compute the solution"); Dynare.jl raises an error with MATLAB's message (cases `o2_det1_o3`,
  `o2_det1_korder`, `o2_det1_o1_korder`, `small_det_o3`). #368: see the next entry.
- **`forecast` at order 2 with varexo_det and a variable list: MATLAB mislabels `Mean`** (2026-12-23,
  pydynare's DYNARE_BUGS.md #368, `test/parity/varexo_det_order2`, case `o2_det1_list`). The order-2
  branch of `simult_varexo_det.m` returns every endogenous variable in declaration order (the order-1
  branch selects the list), and `forecasts.run` stores row `i` as the `i`-th listed variable: with
  `forecast k c y;` MATLAB's `oo_.forecast.Mean.k` is the path of `y` and `Mean.y` that of `k` (the
  fixtures show it: `o2_det1_list` `Mean.k` equals `o2_det1` `Mean.y`); the bands are right. Without a
  list, or with the variables in declaration order from the first one, nothing changes. Dynare.jl
  stores each variable's own path (tested against the run without a list); the comparison with
  MATLAB's labels is `@test_broken`. Decision: the intended result, not MATLAB's (a wrong label without
  an error).
- **varexo_det at order 2: MATLAB's recursion kept as it is** (2026-12-23, `test/parity/varexo_det_order2`
  README): in stochastic_solvers.m the rows of the stochastic shocks in `zu` are zero
  (dyn_second_order_solver.m has an identity there), so the second derivative of the model in a shock and
  a varexo_det does not enter `ghuud` (`o2_det2`, `a = rho*a(-1) + e*(1+tau)`: MATLAB's `ghuud{1}` is 0 in
  the row of `a`, where that derivative is 1); and only the `ghudud` loop adds `ghud{i-1}(kf,:)` to the
  leads of `zudi`. Ported as they are, so that Dynare.jl gives MATLAB's numbers; not checked against an
  independent derivation.
- **After `calib_smoother(parameter_set = ...)`, MATLAB's `forecast` mixes two parameter sets**
  (2026-12-22, `test/parity/estimation_side_effects`, case `se_cs_fc`, `@test_broken`): MATLAB
  leaves `oo_.dr` at the parameters of `parameter_set` while `M_.params` and `Sigma_e` are the
  estimation's, and a following `forecast` uses that rule (Mean differs by up to 0.19). Dynare.jl
  solves again at the context's parameters. Not replicated.
- **Unit root exactly on the criterion in the mode-search objective** (2026-12-22): with
  `lik_init = 1` MATLAB's estimation counts an eigenvalue of modulus 1 as unstable
  (`qz_criterium = 1 - 1e-6`) and returns code 3 with penalty `info(2)`; Dynare.jl's likelihood
  solves with `1 + 1e-6` and returns code 45 (NaN likelihood) with penalty 0.1. Only the check of
  the starting point reclassifies such a point (SW2007 with `calfa = 1`).
- **`forecast` after `stoch_simul(order >= 2)` on a model whose Hessian is structurally zero**
  (SW2007 included): MATLAB falls back to order 1 in `stoch_simul`, restores `options_.order`,
  and `forecast` then fails in `simult_` ("Unrecognized field name 'ghs2'."). Dynare.jl also
  stops, with a message that says why (it ran at order 1 before 2026-12-22).
- **Priors and covariances of shocks: where Dynare.jl and MATLAB differ after the port of
  2026-12-21** (`test/parity/priors_shocks`, fixtures from MATLAB 7.2 on the M4; SW2007 variants
  and NKM). (1) A Weibull prior with a tiny coefficient of variation: MATLAB's `fzero` returns a
  negative shape (-12826.2 at 1e-4, which gives a complex log density); Dynare.jl returns the
  positive root (12824.8), or an error when `log(1+σ²/μ²)` rounds to 0. Above a shape of about
  200 the two roots agree to about 3.5e-12 only (`@test_broken` at 1e-12 for shape 255.8;
  Dynare.jl's root is the closer one to the 256-bit root, the agent's measurement). (2) A
  calibrated covariance `var e, u = c;` with an estimated `stderr` and no estimated `corr`:
  MATLAB sets it to 0 (`check_for_calibrated_covariances.m`, arguably a bug: the `corr` form
  keeps its correlation); Dynare.jl **replicates** MATLAB. (3) A measurement error, or a `corr`
  of measurement errors, on an unobserved variable: MATLAB silently scales another variance or
  stops on a size mismatch; Dynare.jl raises MATLAB's "has to be declared as observable" error.
  (4) `parameter_set = prior_mode` with a uniform prior: MATLAB's prior mode is NaN and
  `calib_smoother` stops ("The steady state has NaNs or Inf."); Dynare.jl uses the mean and
  runs (not changed). (5) MATLAB's definiteness checks of `Sigma_e` and `H` (info
  43/44/71/72): ported 2026-12-23 (`test/parity/covariance_checks`; `ps_corr_first` at `prior_mean`, info 43, is one of these points);
  `shocks(overwrite)` resets the covariance and correlation matrices since 2026-12-23
  (`test/parity/shocks_overwrite`); the calibrated covariances are still recorded at the end of each `shocks` block,
  after the reset, so they hold what the last block left, as MATLAB reads them when the estimation starts. Not run on the correlation variants: mode search, MCMC, smoothers.
- **`M_.sigma_e_is_diagonal` not ported** (2026-12-23): MATLAB reads it only in
  `conditional_variance_decomposition.m` (`sqrt(diag(Sigma_e))` when 1, `chol(Sigma_e)'` when 0); the
  preprocessor sets it to 0 in a block with `corr` or a covariance and to 1 after `shocks(overwrite)`
  without them, so it can be 0 with a diagonal `Sigma_e` (`so_ow_det`). Dynare.jl tests
  `isdiag(Sigma_e)`; the results agree except for a singular diagonal `Sigma_e` with the flag 0, where
  MATLAB's `chol` fails. Not reached by any fixture.
- **Checks of the covariance matrices** (ported 2026-12-23, `src/check_model.jl`,
  `test/parity/covariance_checks`, fixtures from MATLAB 7.2 on the M4). `check_model.m`: MATLAB calls it in
  `stoch_simul.m` (and `cli/prior.m` with `moments`: no `prior` command in Dynare.jl); Dynare.jl at the top
  of `stoch_simul_core!` (the `stoch_simul` statement and `localapproximation!`). MATLAB's other callers of
  `stoch_simul.m`, and so of the check: `discretionary_policy.m`, `+osr/run.m`, `+gsa/stability_mapping.m`,
  `+identification/analysis.m`, `+gui/.../read.m`: none has a counterpart in Dynare.jl (the commands
  raise "Unrecognized statement"). Dynare.jl's internal solutions (`compute_stoch_simul!` in the
  likelihoods, `calib_smoother`, OccBin, extended path) don't go through `stoch_simul_core!`, as MATLAB's
  `dynare_resolve` doesn't call `check_model`. `check_bounds_and_definiteness_estimation.m`: MATLAB calls it in `dsge_likelihood.m`
  (linear and OccBin PKF), `+occbin/IVF_posterior.m`, `dsge_var_likelihood.m`, `non_linear_dsge_likelihood.m`,
  `dsge_conditional_likelihood_1.m`, `get_pstar.m`, `nonlinear-filters/solve_model_for_online_filter.m`,
  `+mom/objective_function.m`; Dynare.jl in `loglikelihood`, `occbin_pkf_loglikelihood`,
  `occbin_ivf_loglikelihood` (the others have no counterpart: DSGE-VAR, nonlinear filters, conditional
  likelihood, method of moments). `minus_logged_prior_density.m` (the same checks on the whole matrices,
  for `prior(optimize)` through `maximize_prior_density.m`/`optimize_prior.m`): no caller in Dynare.jl, not
  ported. What remains different:
  (1) Where `Sigma_e` or `H` is indefinite, or a calibrated variance negative, and no check applies, MATLAB's multivariate Kalman filter uses `log(det(F))` and `inv(F)` whatever the signs of the eigenvalues of `F`. If some period after the presample has `det(F) < 0` (an odd number of negative eigenvalues) the likelihood is complex: info 46, penalty 0.1, "Likelihood is a complex number"; otherwise it is an ordinary real number (info 0), also with an indefinite `F`. Ported 2026-12-23 (KalmanFilterTools `indefinite_F`, `ComplexLikelihoodError`), also for the OccBin PKF (46) and IVF (info 300, penalty 1000); `test/parity/initial_estimation_checks`, whose README has the rules. Only periods whose Cholesky decomposition fails take the new branch: no cost for a positive definite `F`, and the same bits.
  (2) `initial_estimation_checks.m`'s counts of shocks against observed variables: ported 2026-12-23 (`test/parity/initial_estimation_checks`).
  (3) The smoother with these calibrations: ported 2026-12-24 (`test/parity/covariance_checks/test_smoother_indefinite.jl`, README
  "The smoother"; KalmanFilterTools fork `beb3b3e`). MATLAB's multivariate smoother (`missing_DiffuseKalmanSmootherH1_Z.m`) stops
  ("Kalman filter: F is singular in stationary period", code 422) if a variance of `F` is below `kalman_tol` or the rescaled `F`
  is badly conditioned, otherwise it uses `inv(F)` whatever its signs; the univariate one (`kalman_algo` 2 or 4, or after codes
  420/421 of the diffuse filter; `missing_DiffuseKalmanSmootherH3_Z.m`) skips the observations whose variance is not above
  `kalman_tol`. KalmanFilterTools: keyword `kalman_tol` of `kalman_filter!`, `kalman_smoother!`, `diffuse_kalman_smoother!`
  (exceptions `SingularForecastVariance`, `UnivariateSmootherRequired`) and `univariate_kalman_smoother`, a port of `H3_Z` without
  OccBin. Only periods whose Cholesky decomposition fails, or whose factor has a reciprocal condition number below 100 times
  `kalman_tol`, leave the usual path; for a positive definite `F` the results are the same bits (1,321,580 values of SW2007, NKM,
  fs2000 and a trend model compared by the agent with `==`; the lead reran the existing smoother and likelihood tests).
  Behaviour that changes for users: a singular positive semidefinite `F` (perfectly correlated shocks) now stops as in MATLAB;
  before, the smoother ran on and its smoothed values were wrong without a warning. Also fixed: OccBin with `smoother_redux`
  raised a `MethodError` once the smoother had to iterate; the inversion filter smoother stores its results with info 300 (a
  complex likelihood), as `evaluate_smoother.m`.
  What stays different (20 `@test_broken`): (c) a diverging univariate smoother (`me_cov_ka2`, values up to 5e10) agrees to 7e-4
  only (7; the same case with 15 periods agrees); (d) MATLAB's bug in diffuse periods with `Finf = 0` (13: the 11 of before and
  the state in period 0 of `d3m_ok` and `d3m_cov`, which Dynare.jl left NaN and the test skipped). Done since 2026-12-24: (a)
  `noprint` of an earlier command (entry "`noprint` persists"), (b) the smoothed measurement errors of missing observations and
  (e) the unobserved random walk (next entries). From reading, not run: a badly conditioned `F` whose Cholesky factor passes the margin is not seen (the factor bounds
  the condition number from below only), nor a well conditioned `F` with variances below 1e-10 (MATLAB: 422).
  (4) `stoch_simul` with an indefinite calibrated `Sigma_e` (pairwise consistent, `cc_indef`): both stop on
  a Cholesky decomposition, MATLAB with "Matrix must be positive definite.", Dynare.jl with
  `PosDefException`. And a failed Blanchard-Kahn condition in `stoch_simul` (`cc_current`): MATLAB's
  message "Blanchard & Kahn conditions are not satisfied: indeterminacy.", Dynare.jl the solver's
  `UndeterminateSystemException`. Not changed.
  (5) Codes 71/72 are ported but have no fixture: unreachable from MATLAB's objectives except at rounding
  level (README.md of the folder).
  (6) MATLAB's `minus_logged_prior_density.m` (7.2) has `return4` instead of `return` after info 71
  (line 94): MATLAB would stop with "Unrecognized function or variable 'return4'" there; not reached (no
  caller in Dynare.jl, and 71 is unreachable after 43).
  (7) (From reading, not run.) The IVF smoother (`occbin_ivf_smoother`, through `occbin_ivf_loglikelihood`) now raises the
  `CovarianceMatrixError` at a point that fails the checks; MATLAB's `IVF_posterior` returns early there
  without setting `atT`/`innov` (not initialised before the return), and its callers stop with "Output argument ... not assigned". Not tested.
  (8) Skewed shocks (`M_.Skew_e`, `check_model.m`'s bound on the skewness): Dynare.jl has none (`skew`
  raises an error), not ported. The perfect foresight error for variables that don't appear in the
  current period (`perfect_foresight_setup.m`) and the OSR one (`+osr/run.m`) are not ported (not part of
  `check_model.m`).
  Treatment by the optimisers and the MCMC: MATLAB's optimizers minimize `base_penalty + info(4)` at a rejected point
  (`optimization/penalty_objective_function.m`); Dynare.jl's newrat and csminwel the same through
  `newrat_penalty_objective` with the code and penalty that `newrat_objective` now returns (before: 50 and
  0.1 for the linear filter, 320 for the PKF, or a finite value where the filter didn't fail). MATLAB's MCMC
  rejects the draw (`posterior_sampler_iteration.m`: `logpost = -fval = -Inf`); Dynare.jl's
  `DSGELogPosteriorDensity` returns `-Inf` (before: the filter's value). Dynare.jl's other optimizers (Optim
  through `-p(θ)`) see `Inf`, not the penalty: unchanged, as for every other rejection.
- **Initial checks of the estimation, what differs** (2026-12-23, `test/parity/initial_estimation_checks`):
  (1) `kalman_algo` 2 or 4 with the OccBin inversion filter: as MATLAB since 2026-12-24 (part d of the fixtures, `fixtures_kalman_algo.csv`). `IVF_posterior.m` doesn't read the option; `kalman_algo = 4` implies `lik_init = 3`, hence `qz_criterium = 1 + 1e-6`, which only changes the penalty of Blanchard-Kahn failures. The piecewise Kalman smoother after such an estimation gives the results of `kalman_algo = 0`. The piecewise Kalman filter with `kalman_algo` 2/4 keeps MATLAB's error; the other values and options: entry "OccBin with the options of the filter". (2) With missing observations in several series, MATLAB's messages for the inversion
  filter pair the names wrongly (`fprintf` takes all the series, then all the shocks: "The data series yg contains NaN, I am
  therefore dropping shock pi"); Dynare.jl prints the right pairs (1 `@test_broken`). (3) Not ported, features Dynare.jl lacks:
  particle filters (61-77, 110-128, 262-266), `mode_compute` 11 and 13, slice
  sampler with `estimate_initial_states_endogenous_prior` (174-183), maximum likelihood. The data can't be complex in
  Dynare.jl (215-217). `mh_tune_jscale` with fewer iterations than its step size (285-287): a warning, those keys are not options of the command.
  (4) The advice on `use_calibration` that `dynare_estimation_1.m` prints after an error of these checks is not printed.
- **`NaN` in a CSV data file** (fixed 2026-12-23, `get_transposed_data!`, `src/data.jl`): `estimation` read the text
  `NaN` as a number and the likelihood was NaN; it is a missing observation, as in MATLAB (an empty field already was).
- **Diffuse filter with an indefinite matrix** (ported 2026-12-24, `test/parity/initial_estimation_checks/test_indefinite_diffuse.jl`,
  part e of the folder's fixtures; KalmanFilterTools `kalman_filter_d_likelihood(...; complex_likelihood)`): `kalman_filter_d.m` takes
  `log(det(Fstar))` only in diffuse periods with `Finf = 0`, so only with missing observations; it is complex there (info 46) if
  the period is after the presample. With `Finf` singular but not zero the univariate diffuse filter runs: 45 for a negative
  variance. Codes, penalties and the real values agree (1313 checks, no `@test_broken`).
- **OccBin smoother with a negative variance** (ported 2026-12-24, NKM, 10 observations; `test_smoother_indefinite.jl`, 5013
  checks, no `@test_broken`): the linear smoother comes first and stops the run with code 422 if a variance of `F` is negative
  (not with `kalman_algo = 2`); the piecewise smoother always uses `kalman_update_algo_3.m` (`kalman_update_algo_1.m` is reached
  from the likelihood only), whose states and shocks are real: only the likelihood contribution that chooses between regimes is
  complex (`PKFLik`). Series and regimes agree.
- **Diffuse smoother, periods with `Finf = 0`** (fixed 2026-12-24, `test/parity/covariance_checks/test_smoother_diffuse.jl`;
  KalmanFilterTools fork). `diffuse_kalman_smoother_coda!` put `Z'*inv(Fstar)*v` in `r1` (the smoothed observed variables
  missed the data by up to 0.24); it now has its own branch for these periods (DK (2003), eq. (14)), also for periods without
  any observation (before: `BoundsError`). The other periods keep their code and their bits. MATLAB 7.2 has bugs there in both
  smoothers. `missing_DiffuseKalmanSmootherH1_Z.m` (`kalman_algo` 3): `atilde(:,t)` is not set, so the updated variables and
  the next prediction are 0 (and through the innovations every later result, less and less); `-Lstar'*r0` for `+`;
  `T'*N_2*T'` for `T'*N_2*T`; `r0`, `N` stay 0 in a diffuse period without observations.
  `missing_DiffuseKalmanSmootherH3_Z.m` (`kalman_algo` 4): every series is right, but `N_1` is left unchanged at an observation
  with `Finf = 0` (right: `N_1*L_i`), so `State_uncertainty` is wrong in the diffuse periods (up to 7e-3 here). Dynare.jl gives
  the intended results: H3_Z's series, H1_Z's variances where they are right (largest gap 3.3e-16); elsewhere `@test_broken`
  (54 in the new test: comparisons with results that the bugs spoil; where neither MATLAB variance is right, cases `d3e_*`
  and `dsum_*`, the variances are compared with Gaussian conditioning in high precision on the first 8 periods, gap 1e-17,
  and the recursion is checked in the fork's `test_diffuse_finf0.jl` against the smoother's definition). MATLAB's two smoothers agree
  to 2.3e-16 where no period has `Finf = 0`, so the plain tolerance applies.
  The same `N_1` bug was in KalmanFilterTools' two univariate recursions (the step of `diffuse_kalman_smoother_coda!` for a
  singular `Finf`, and `univariate_kalman_smoother`): fixed 2026-12-24 (`N1*L_i`; fork commit `064313f`), the series keep
  their bits. MATLAB's `State_uncertainty` is therefore also wrong with `kalman_algo` 3 where it switches to H3_Z (`Finf`
  singular, code 420; cases `dsum_ok`, `dsum_me`, `est_dsum`, up to 5.0e-3): Dynare.jl's test smoother agreed with it only
  because it had the same bug, and the six checks are now `@test_broken` beside the check against the definition. No
  command gives these variances: the diffuse filter with `smoothed_state_uncertainty` raises an error without OccBin.
  **`occbin_diffuse_backward!`** (`src/occbin/diffuse.jl`), a port of H3_Z, had the same line; fixed 2026-12-25 (the user's
  decision): `N1*L_i`. **Behaviour that changes for users**: `estimation` with OccBin, the diffuse filter, unit roots and
  `smoothed_state_uncertainty` gives the right variances of the diffuse periods and of period 0, where stock MATLAB's are
  wrong (by up to 1.6e-3 in our runs of NKM with a random walk). No series, shock or regime moves (973,189 values of the
  smoothers of 38 unit-root runs compared with `==` by the agent: only the variances of the four runs whose diffuse periods
  have `Finf = 0` differ). After an MCMC with the same options the random initial state of each draw is drawn from the
  variance of period 0, so the smoothed series of the draws change there too: tested since 2026-12-25 against the corrected
  MATLAB with the same random numbers (`test_occbin_mcmc_initial.jl`, entry "The random initial state of the smoother after
  an MCMC"). Reference: Dynare 7.2 with that line corrected, `test/parity/_common/use_fixed_diffuse_smoother72.m` (it
  writes a corrected copy of the installed file into the temporary run folder by exact text replacement; nothing under the
  install changes and no copy of Dynare's file is in the repository), tested in
  `test/parity/occbin_filter_options/test_occbin_fixed_n1.jl` (7 runs, stock and corrected, 3275 checks, largest gap 2.9e-15;
  whole covariance matrices of periods 0 to 6, variances of all periods). In `test_occbin_filter_options.jl` the variances
  where stock and corrected MATLAB differ by more than the tolerance are `@test_broken` (6, all of `ylev`: period 1 of
  `rw_full`, `rw_me`, `rw_gap`, periods 1 to 3 of `rw_late`; selected from the fixtures, stock against corrected).
  **The linear diffuse smoother against corrected MATLAB** (2026-12-25): `test_smoother_diffuse.jl` now also compares every
  result that the bugs of H1_Z and H3_Z spoil with MATLAB with those bugs corrected (set `h3_n1`: the line above; set `h1`:
  the four of H1_Z, each with its equation in the helper): all agree (largest gap 3.6e-16), beside the 54 `@test_broken`
  against stock MATLAB, which stay. From reading only, not corrected: where `Finf = 0` and `Fstar = 0` together H1_Z leaves
  `atilde` at 0, and in a diffuse period without observations it doesn't set `aK` (the filtered variables of the next period
  stay 0); no fixture depends on either.
  Also in the fork: the diffuse phase ends when no observed variable depends on what is left of `Pinf`, as MATLAB
  (`rank(Z*Pinf*Z') = 0`, `kalman_filter_d.m` and the smoothers); the state variances of all diffuse periods used `N1` for its
  transpose (`get_Valpha!`, `update_N2!`; MATLAB line 423), the variances of the measurement errors `K1` for `K0`, and the
  measurement errors went to the first rows with missing data. Dynare.jl's commands don't use these variances.
- **Diffuse smoother, unit roots that the data don't identify, and the start** (fixed 2026-12-24): period 0 is a step of
  MATLAB's filter (`T*Pstar*T' + R*Q*R'`). `diffuse_smoother_results` makes it where a result depends on it
  (`diffuse_start_matters`: a unit root, or a combination of them, never identified or left out of `Pinf`, or not yet
  identified in a period with `Finf = 0` or singular: then the updated variables depend on it); elsewhere it starts from
  `Pstar` as before, with the same bits. The likelihood starts from `Pstar` in MATLAB and Dynare.jl, and agrees (7e-16 in the
  three estimation cases). The smoothed state in period 0 is now given with `diffuse_filter` (it was NaN; 3 `@test_broken`
  of `test_estimation_options3.jl` are tests again). If the data identify only a combination of unit roots, the fork's
  smoother stopped with an error; it runs.
- **Smoothed measurement errors of missing observations** (fixed 2026-12-24): NaN as in MATLAB (they were 0); with
  `kalman_algo` 2 or 4 and correlated measurement errors (MATLAB puts them in the state vector) their expectation given the
  others, 0 if nothing is observed (`missing_measurement_errors!`). **Behaviour that changes for users**: NaN where 0 was.
  The graph of the smoothed measurement errors skips them, as MATLAB's `max` does (`posterior_graphs.jl`; from reading, not
  run). Remaining: where `Finf = 0` and `Fstar` is indefinite (`d3m_mecov`) Dynare.jl runs the univariate smoother, which
  gives values where MATLAB's (buggy) multivariate one has NaN. `smoother_redux` with `kalman_algo = 2`, correlated errors
  and missing data runs in Dynare.jl where MATLAB stops: no reference.
- **Dynare 7.2 bug, `smoothed_state_uncertainty` with the univariate smoother and correlated measurement errors** (run in
  MATLAB): `estimation(..., smoother, consider_all_endogenous, smoothed_state_uncertainty, kalman_algo = 2)` stops in
  `store_smoother_results.m:265` ("Unable to perform assignment ..."): `DsgeSmoother.m` takes the measurement errors out of
  `state_uncertainty` but not of `state_uncertainty0`. Dynare.jl runs. `calib_smoother(smoother_redux, kalman_algo = 2)`
  with correlated measurement errors stops too (a size mismatch); Dynare.jl runs, without a reference.
- **Bit comparison of the smoother changes** (2026-12-24): the builds before and after on SW2007, NKM (linear, PKF and
  inversion filter smoothers), fs2000, the trend model with one and two observed variables and nine cases of
  `covariance_checks`, smoothers and likelihoods: 1,331,390 values compared with `==`, 53 differ, all intended (26 values of
  the state in period 0 with the diffuse filter, NaN before; 27 smoothed measurement errors of missing observations, 0
  before). The agent's comparison; the lead reran the test files.
- **SW2007 coverage of what was tested only on fs2000** (2026-12-25, the user's request; `test/parity/sw2007_coverage`, 484
  checks and 2 `@test_broken`, largest gap 5.6e-12; tests only, no source change). On Smets and Wouters (2007) at its mode
  file: missing observations in the linear likelihood (multivariate and univariate filter, with and without the switch to
  the steady-state filter: with the gaps MATLAB switches in periods 187 to 193 at `riccati_tol` 1e-2 and never at 1e-3) and
  in the smoother; `kalman_algo` 1 to 4, `diffuse_filter`, `presample`, and MATLAB's errors for `lik_init = 3` with
  `kalman_algo` 1 and 2; `smoother2histval` with and without `outfile`, `histval_file` on Dynare.jl's and on MATLAB's file,
  and `forecast` from them (a non-zero mean, unlike the `sw_fc` case of `test/parity/forecast`); `smoother_redux`, also with
  missing observations. The 2 marks: the pinned preprocessor rejects `frequentist_smoother` (known); with the option set in
  the parsed statement Dynare.jl stores no smoother, as MATLAB. **Bug of Dynare 7.2 met:** `estimation(..., smoother,
  forecast = 4, frequentist_smoother = false)` crashes with `Unrecognized field name "SmoothedVariables".`
  (`sw_cov_nofreq_fc.mod`); Dynare.jl raises its own error. Not shown by the values:
  `use_univariate_filters_if_singularity_is_detected = 0` changes nothing on SW2007, and MATLAB's smoothers with
  `kalman_algo` 1 and 2 differ by at most 2.3e-13 there. The survey behind this list (which fs2000 tests have an SW2007 or
  NKM twin, which should stay on fs2000: `loglinear`/`logdata`, orders 2 and 3, the singular and badly scaled filter points,
  the numerical-steady-state MCMC) is summarised in the batch report; no fs2000 test was removed.
  **Second round** (2026-12-25, `test_sw2007_commands.jl`, 536 checks and 1 `@test_broken`): `forecast` with a `histval`
  block, `conf_sig`, with and without the smoother, with measurement errors and the arrays of its graphs (1.5e-13);
  `calib_smoother` with `kalman_algo` 2, 3, 4, `filter_decomposition`, `filter_covariance`, a sample window,
  `filter_initial_state`, `parameter_set = prior_mean` and `prior_mode`, and MATLAB's two errors; the `mode_check` options
  (3.6e-13); `shock_decomposition` with `prior_mean` and the plot selection (5.3e-11); `conditional_forecast` with
  `conf_sig`, `histval`, the calibration after an estimation, and the arrays of `plot_conditional_forecast` (2.8e-13).
  **Ill-conditioned family, listed by cause:** `calib_smoother` at SW2007's calibration (`crhoa = .9977`,
  `crhog = .9957`): MATLAB's own smoothed, updated and filtered series move by up to 6e-9 when parameters and shock
  standard deviations move by 1e-13 (4 runs, the convention of the other folders; `commands_fixtures_noise.csv`). Every
  point of the six calibration runs is listed, with MATLAB's movement measured at each; the largest gap is 2.8e-9, at most
  0.16 of its bound. The runs at the prior mean and mode pass the plain rule (1.3e-11). **The mark:** `shock_decomposition`
  with an `epilogue` block and `with_epilogue`: Dynare.jl raises "with_epilogue is not supported yet" (the JSON of the
  pinned preprocessor has no epilogue block); MATLAB's values are in the fixture. Met on the way: MATLAB stores no
  conditional decomposition for the vintage equal to `nobs`; its preprocessor rejects epilogue variables in the variable
  list of `shock_decomposition` although they are rows of the result.
- **The random initial state of the smoother after an MCMC (OccBin, `smoothed_state_uncertainty`)** (2026-12-25,
  `test/parity/occbin_filter_options/test_occbin_mcmc_initial.jl`, 124 checks and 12 `@test_broken`).
  `prior_posterior_statistics_core.m` draws `x0 = U*sqrt(X)*randn + a0` from the singular value decomposition of the
  symmetrized variance `V0` of the state in period 0, without the singular values at or below `kalman_tol`, no jitter;
  Dynare.jl does the same. **With unit roots and the diffuse filter stock 7.2's `V0` (the `N_1` line) is not a covariance
  matrix**: on NKM with a random walk its smallest eigenvalue is -5.0e-4 to -1.0e-4 (30 posterior draws in three cases), the
  largest 0.02 to 0.05. MATLAB gives no message, as the singular values are the absolute values of the eigenvalues, and
  draws from another distribution. With the line corrected the smallest eigenvalue is 0 to rounding. At the same parameter
  draws and random numbers the correction moves the smoothed variables of a draw by up to 0.015 to 0.13 (largest per draw).
  Dynare.jl against the corrected MATLAB with MATLAB's random numbers: largest gap 1.2e-12 (smoothed shocks), 4.9e-14
  (smoothed variables), 1.1e-14 (`V0`), regimes equal. Stock 7.2's posterior means and variances are `@test_broken` (12,
  selected from stock against corrected MATLAB). The piecewise smoother after the likelihood of the inversion filter draws
  initial states too; with `smoother_inversion_filter` MATLAB drops the option (tested: no random state).
  - `posterior_smoother` has a new optional argument `initial_state_draws` (for each draw a matrix of standard normal
    numbers, a column for each random state). The sign of a singular vector depends on the LAPACK library, so the tests
    change the sign of a number where Dynare.jl's singular vector is minus MATLAB's, after checking that the columns agree
    otherwise (`initial_state_lib.jl`; needed for 4 of the 70 vectors of one forecast case on the M4, for none of the other
    570).
  - The NKM statistical test of the random initial states (`test_occbin_smoother_mcmc.jl`) has a deterministic comparison
    beside it since 2026-12-25 (`fixtures_smoother_mcmc_pkf_initial.csv`, MATLAB's own random numbers): largest gap 1.2e-12,
    regimes equal. The statistical test stays.
  - Not exercised by any run: the other tries after a failed smoother (every draw needed one try). **Open, from reading:**
    if the realtime pass of the restarted smoother fails, `occbin_dsge_smoother` raises an `OccbinUnsupportedError`, which
    stops the posterior smoother, where MATLAB goes on with the linear smoother and its other tries.
- **Forecasts per posterior draw with OccBin** (2026-12-25, the user's request; `test/parity/occbin_forecast_mcmc`, 211 checks
  and 20 `@test_broken`; `occbin_posterior_draw_forecasts!` in `src/estimation/posterior_smoother.jl`). `estimation(mh_replic > 0,
  forecast = h)` with OccBin constraints: per draw, the piecewise-linear simulation from the last smoothed state (PKF or
  inversion filter), without shocks (`mean_forecast`), with one draw of shocks (`point_forecast`) and with measurement errors
  (`point_forecast_me`). **Dynare.jl differs from stock 7.2 on purpose**: three bugs of `prior_posterior_statistics_core.m`,
  established by MATLAB runs on NKM (`checks.txt`, `stock_*.csv`; the lead regenerated every fixture bit for bit):
  (1) the horizon passed to `occbin.forecast` is the constant 8: with another `forecast` the estimation stops after the MCMC
  ("Arrays have incompatible sizes for this operation.", stock line 436);
  (2) `M_.endo_histval` is given as a deviation, and `occbin.forecast` subtracts the steady state from it;
  (3) the steady state is added to a path that `occbin.solver` returns in levels.
  With `forecast = 8` stock 7.2 runs without a message and stores wrong numbers (14 to 19 away; e.g. a gross nominal interest
  rate of 2.008); they equal, to 3.6e-15, the steady state plus the path that starts at the deviation less the steady state.
  The reference is Dynare 7.2 with these corrected at run time (`test/parity/_common/use_replaced_dynare72.m`: exact text
  replacements in a copy in the temporary run folder), and equals direct calls of `occbin.solver` within 1.8e-15. Largest gap
  of Dynare.jl with it: 2.6e-13 (`lik_init = 2`), 3.5e-14 otherwise. Stock 7.2's posterior means are `@test_broken`
  comparisons (10). From reading Dynare's public `master` on 2026-12-25 (through a page reader, not compared line by line):
  the constant 8, the deviation and the added steady state are still there. To report upstream, if the user wants.
  - A forecast simulation that fails: stock 7.2 stops the estimation, after the MCMC (runs with
    `options_.occbin.forecast.maxit = 2`: "OccBin: Simulation did not converge, increase maxit or check_ahead_periods." for
    the one without shocks, "Index in position 2 exceeds array bounds." for the one with shocks). **Dynare.jl's choice (the
    lead's, reported to the user)**: it prints the message and leaves the draw out of the statistics of the forecasts, not
    of the smoother; an error if every draw fails. No failure was seen on NKM in 2400 random shock sequences (shocks scaled
    by 1 to 20); the test provokes one by swapping the constraint function.
  - The shocks are `U*sqrt(S)*z` (singular value decomposition of the covariance matrix), as `occbin.forecast`, not `chol` as
    without OccBin. For the measurement errors MATLAB's upper Cholesky factor, as without OccBin. With correlated shocks the
    point forecast depends on the signs of the singular vectors, i.e. on LAPACK (case `m8`).
  - The solver's `maxit = 30` and `check_ahead_periods = 30` are MATLAB's defaults of `options_.occbin.forecast`; these native
    options (`options_.occbin.forecast.*`, `SHOCKS0`, `frcst_regimes`, `replic`, `qmc`) are not read.
  - Compared since 2026-12-25 with the corrected MATLAB (`make_fixtures_options.m`): `diffuse_filter` and `lik_init = 5` on
    NKM with a unit root, `lik_init = 5` and `presample` on NKM, `smoothed_state_uncertainty` (random initial states,
    MATLAB's random numbers) on NKM and, with the diffuse filter, with a unit root (there also the `N_1` line corrected):
    largest gap 3.6e-14 (forecasts), 5.1e-13 (random initial states). `lik_init = 4` has no reference on the M4: MATLAB's
    likelihood falls back on `lik_init = 1`, the MCMC runs, and the smoother of the first posterior draw stops with the
    error of the mex file; only tested that Dynare.jl runs. Two constraints: the OccBin smoother refuses them. `loglinear`,
    `prefilter`, trends and `maximum_lag > 1`: errors as before.
  - With `presample = 10` (case `s8`) stock 7.2 stops: from its wrong initial state the simulation with shocks of a draw
    fails (console: "forecast simulation was only successful in 0 of 1 simulations"; then the error "Index in position 2
    exceeds array bounds."): a failure in ordinary use, not provoked.
  - Checked in the runs of stock 7.2: the order of the variables is right; `oo_.steady_state` is not the draw's steady state
    in the loop (up to 6.3e-2 away on NKM), and it is what stock 7.2 subtracts from the initial state, while the draw's own
    is added; `frcst_regimes` and `SHOCKS0` are empty; a `shocks(surprise)` block doesn't enter the forecast.
  - The regime matrices are computed once more per draw (no new solution of the model), because `occbin_dsge_smoother` and
    `occbin_ivf_smoother` don't return theirs: about 2 ms for both forecasts of a draw.
- **OccBin with the options of the filter** (2026-12-24, `test/parity/occbin_filter_options`: 2661 checks and 6 `@test_broken`, the variances of the diffuse periods that differ from stock MATLAB's where `Finf = 0` since the fix of 2026-12-25, entry "Diffuse smoother, periods with `Finf = 0`"; leftovers the same day in `test_occbin_filter_leftovers.jl`, 640 checks and 2 `@test_broken`, see (2) and (4);
  `src/occbin/diffuse.jl`). What MATLAB 7.2 does, and Dynare.jl now:
  - `kalman_algo = 1`: the default, bit for bit. `kalman_algo = 3`, `lik_init = 3` and `diffuse_filter` are the same thing; on
    a stationary model they give the default up to rounding (another algorithm for the unconditional variance). With `d > 0`
    diffuse periods (unit roots) the constraint is ignored in periods 1 to `d + 1`
    (`first_period_occbin_update = max(t+1, 1)` in `missing_observations_kalman_filter.m`, `t+2` in
    `missing_DiffuseKalmanSmootherH3_Z.m`): no message says so. Reproduced.
  - `lik_init = 2`: variance `10 I` of the state in period 0 (in the linear filter it is that of period 1).
  - The inversion filter ignores `lik_init`, `kalman_algo` and `diffuse_filter` (bit for bit), but for `qz_criterium`: models
    with unit roots need `lik_init` 2 or 3. It runs with `lik_init = 3` and `kalman_algo` 1 or 2, an error with the PKF.
  - `presample`: every period is filtered, the first ones are left out of the sum (and of DLIK, newrat's outer product). A
    failure in the presample is still a failure. The smoothers ignore it.
  - **What differs**: (1) `lik_init` 4 and 5: run since 2026-12-24 (`test/parity/lik_init45`, entry "`lik_init` 4 and 5"
    below; the bit-for-bit equality of 4 with the default on NKM came from a mex file that doesn't load on the M4). (2) A model with a unit root and `lik_init = 1`: MATLAB's error 3, now also
    in Dynare.jl's OccBin filters (`occbin_check_unit_roots`; before, they went on: **behaviour that changes for users**).
    Where the unit root counted as unstable makes up for a missing unstable root, MATLAB fails the rank condition (info 5,
    `info(2) = -log(rcond)`, Inf there, penalty 0.1); `newrat_objective` gives the same since 2026-12-24
    (`blanchard_kahn_rcond`, the reciprocal condition number of MATLAB's `Z22`), also without constraints, and
    `initial_estimation_checks` reports MATLAB's message for code 5 (the message and the linear branch there are not
    compared with MATLAB). The linear objective with a unit root and `lik_init = 1` returned 45; it gives MATLAB's 3 with
    its penalty (`nkm_rw_linear.inc`). Where the unit root is that of a
    forward-looking variable (`c = c(+1) + y`, `unit_forward.inc`) the rank condition holds and MATLAB, with `lik_init = 1`,
    solves the model; so does Dynare.jl since 2026-12-25 in the linear likelihood, the estimation, its smoother and
    `calib_smoother` (`retry_with_matlab_qz_criterium` in `src/estimation/newrat.jl`, `test_occbin_filter_forward.jl`, 65
    checks, largest gap 8.9e-16): its solver, whose criterion is `1 + 1e-6`, runs again with MATLAB's `1 - 1e-6` only where
    it finds indeterminacy and MATLAB's Blanchard-Kahn and rank conditions hold at that criterion, so the default path keeps
    its bits (the objective at 826 evaluations on SW2007 and NKM, PKF and IVF, `==` before and after; the agent's check).
    **Open:** the OccBin filters (`src/occbin/pkf.jl`, `ivf.jl`) call the solver without the wrapper: a model with OccBin
    constraints and a forward-looking unit root with `lik_init = 1` would still give code 50 (from reading; no such model was
    run in MATLAB or Julia).
    (3) `lik_init = 3` with a singular `Finf` and correlated measurement errors: an error (from reading, MATLAB augments the
    state vector but not the regime matrices). (4) A failed realtime pass of the smoother with diffuse periods: MATLAB goes on from the shocks and the initial state of
    the linear diffuse smoother, with the reference regime as the realtime history; so does Dynare.jl (tested through
    `calib_smoother` with prior draws of `pkf_branch_scan.csv` as the calibration: draw 63 converges, 4 runs, warning 320;
    draws 24, 46 and 79 end with error 322 in both). **Bug of Dynare 7.2**: with `smoother_redux` and a failed realtime pass
    MATLAB stops ("Index in position 1 exceeds array bounds"; from reading, `DsgeSmoother.m` returns before it rebuilds the
    variables left out of the state vector); Dynare.jl runs (1 `@test_broken`) and gives the smoothed values of MATLAB's
    run without the option. **The regimes after a failed conditional smoother** (found at draw 79; not specific to diffuse
    periods): when the OccBin update of the conditional smoother fails, MATLAB's `regime_history` is `[]`, and the test
    `isequal(out.regime_history(1:0), regime_history(1:0))` of `DSGE_smoother.m` compares an empty structure with an empty
    matrix: false, error 322, and the regimes of the simulation that follows are dropped (a quirk of Dynare 7.2, traced in
    MATLAB on that one case). Dynare.jl kept the simulation's regimes; it now does as MATLAB. No smoothed value of the
    existing fixtures moved. (5) The linear smoother
    stored beside the OccBin one (`results.occbin.smoother.linear_smoother`) has no state uncertainty with unit roots, and
    with `smoother_redux` it is that of the full state vector. (6) The `forecast` option (no MCMC) with the diffuse filter and OccBin: done
    2026-12-24. MATLAB's classical forecast is linear (`+forecasts/run.m`), from the last smoothed values of the OccBin
    smoother, also when the constraint binds in the last period. After an MCMC: ported 2026-12-25, entry "Forecasts per
    posterior draw with OccBin". (7) `calib_smoother(diffuse_filter)` with OccBin: done 2026-12-24 (row `calib_smoother`); with OccBin,
    `filter_covariance`, `filter_decomposition`, `filter_initial_state` and `diffuse_kalman_tol` stay errors, and
    `shock_decomposition` after it is not tested. MATLAB's own error for a unit root without the option depends on an
    earlier `noprint` (a Blanchard-Kahn message without it, "Output argument 'trend_addition' ... not assigned" with it).
  - **The `estimation` command from start to end** (2026-12-24, `test/parity/occbin_filter_estimation`, 283 checks, 1
    `@test_broken`; no source changed), 120 observations: `presample = 4` and `lik_init = 2` with the PKF, `presample = 4`
    with the inversion filter, `diffuse_filter` on NKM with a unit root. A newrat search of 2 iterations, the Hessian and
    the Laplace approximation, the smoother after the search, and (the first two) an MCMC of 2 x 300 draws with MATLAB's
    random numbers and the smoother at the posterior mean. Dynare.jl gives MATLAB's codes, penalties, values and terms of
    the periods at every point that MATLAB's search visited, the same draws, the same smoothed variables in all 120 periods
    (`presample` doesn't shorten them). The lead regenerated the four fixture sets: MATLAB repeats them bit for bit.
    - **Points at a jump.** newrat closes in on jumps of the piecewise objective: in the search with `presample = 4`,
      evaluations 312 to 317 lie on one to the last digits (the term of period 45 changes by 0.63 when the parameters move
      by 1e-15). Cause: the update of a period is made from the reference regime and from the regime found before, and
      where the two solutions differ their likelihoods are combined, `-2 log(sum(exp(-l/2)))`
      (`+occbin/kalman_update_engine.m`, line 495); when they become the same regime the term loses up to `log(2)`. MATLAB
      and Dynare.jl fall on different sides at 5 evaluations; MATLAB's own value changes sides at 123 of the 505 with
      parameters moved by 1e-13. There the test asks for MATLAB's value or that of the other side of the jump (plain
      tolerance), which is more than the measured-noise criterion asks.
    - **Measured-noise criterion, families listed by cause** (MATLAB's movement measured at every member; the plain rule
      stays wherever ten times the movement doesn't exceed it): everything with `lik_init = 2`; every point of the searches;
      newrat's outer product at every point; every Hessian and Laplace approximation. The agent had listed the Hessians of
      two prior draws only, after one missed; the lead listed them all and had MATLAB's movement measured: it exceeds a
      tenth of the plain rule at 4 of the 12 other points too. Largest gap over bound: 0.50 (a line-search point of
      `rw_diffuse`), 0.14 for the Hessians.
    - **One `@test_broken`**: newrat replayed with MATLAB's values asks for MATLAB's 554 points in order and ends where
      MATLAB ends, but 25 of them, from evaluation 246 on (one line search), differ by up to 2e-3 relative. The outer
      product of gradients has condition number 1.4e13 there, because the finite differences straddle the jump, and
      roundoff in its inverse gives another direction (LU in `mr_hessian`, Cholesky in MATLAB's `\`; with Cholesky the gap
      is 8e-4, so the factorization is not the cause).
    - Dynare.jl's own search parts from MATLAB's at evaluation 30 (4 with `lik_init = 2`), as without these options, and
      ends elsewhere (reported, not tested): minus log posterior -1635.19 (MATLAB -1617.63) with `presample = 4`, -1656.09
      (-1660.35) with `lik_init = 2`, -1627.16 (-1625.91) with the inversion filter, -2014.78 (-2021.00) with the unit root.
  - Not compared with MATLAB: the values of the IVF smoother with `kalman_algo = 1`; an MCMC with the inversion filter or
    `diffuse_filter` and these options; the smoother per posterior draw (`smoother` with `mh_replic > 0`) with these options.
  - **Bugs of Dynare 7.2 met**: (a) `missing_observations_kalman_filter.m` leaves `a0(:,t)` and `P0(:,:,t)` at zero in a
    period without observations before `first_period_occbin_update`: when nothing is observed in period `d + 1`, the
    piecewise filter restarts in `d + 2` from the steady state known exactly (the smoother, H3_Z.m, doesn't). Reproduced
    (`rwgap` agrees with MATLAB). (b) `occbin.solver` keeps the model's matrices in persistent variables
    (`solve_one_constraint.m`, `mkdatap_anticipated_dyn.m`): a model of another size in the same MATLAB session stops with
    "Unable to perform assignment ..."; `clear functions` avoids it (the fixture script does; DYNARE_BUGS.md #1018).
  - **Ill-conditioned points**: `lik_init = 2` (initial variance 10, states with standard deviations near 0.005): MATLAB's
    own objective moves by 2e-6 to 1e-2 when the parameters move by 1e-13 (relative; measured by `make_fixtures.m` at
    every point). Every point of the piecewise filter with that setting is listed (39 objective points and their terms;
    MATLAB's movement exceeds a tenth of the plain tolerance at 30 of them, the others keep the plain rule), and the smoothed
    variances of 3 runs, and compared with the measured-noise criterion (largest gap 0.66 of its bound on the M4); the
    smoothed variables meet the plain tolerance. First only the points that missed the plain tolerance on the M4 were
    listed: on the 2013 Mac Pro two other points missed it under Julia 1.13 and seven checks under Julia 1.10 (gaps 2.5e-9 to
    4.1e-9, inside MATLAB's noise), so the list is by setting, not by gap.
  - Default path (`kalman_algo = 0`, `lik_init = 1`, `presample = 0`): the same bits before and after (objective, code,
    penalty and terms at 201 points for both filters, 6 smoother runs; the agent's comparison).
- **`lik_init` 4 and 5** (2026-12-24, `test/parity/lik_init45`, 2113 checks and 4 `@test_broken`;
  `src/estimation/initial_variance.jl`; from the stock text of estimation/dsge_likelihood.m, section 3, and
  kalman/DsgeSmoother.m, section 3).
  - *`lik_init = 4`*: `kalman_steady_state` in Julia (generalized Schur form of the extended pencil, LinearAlgebra only)
    replaces Dynare's mex file. **The mex file of the macOS arm64 package of Dynare 7.2 can't be loaded** (SLICOT's
    `sb02od_` is missing): on an M-series Mac MATLAB's likelihood silently switches to `lik_init = 1` in every evaluation
    and its smoother stops with an error. The x86_64 package's loads, so **the fixtures of this folder are from the Mac
    Pro** (MATLAB R2025b), the only fixture set not from the M4. Dynare.jl's initial variance agrees with the mex file's to
    5.0e-14, the linear likelihoods to 1.0e-11, the piecewise filter and the smoothers within the tolerance; a second
    comparison is with the fixed point of the filter's variance recursion computed in MATLAB. With this option Dynare.jl's
    numbers therefore differ from those of MATLAB on an M-series Mac (NKM at the prior mean, objective: -1615.0006 with the
    fallback, -1613.0382 with the solution). `Dynare.set_riccati_solver!(context, false)` gives that MATLAB's behaviour
    (used against the M4's `lik4` fixtures of `occbin_filter_options`).
  - *Where there is no stabilizing solution* (eigenvalues of the pencil on the unit circle: observed growth rates of
    stationary variables without measurement errors, so **Smets and Wouters (2007)**; an unobserved unit root): Dynare's
    solver finds a solution or fails from one parameter vector to the next, as rounding puts these eigenvalues inside or
    outside the circle. On the Mac Pro it switches to `lik_init = 1` at 2 of the 4 points of SW2007 and finds a solution at
    the other 2 (the mode: 1958.35 for 1803.39), and with the parameters moved by 1e-13 the outcome changes in 1 to 3 of 4
    runs at every one of them (measured by the script at every point of the linear cases: 0 of 4 everywhere else).
    Dynare.jl counts eigenvalues within 1e-6 of the circle as on it and always switches (a warning once per context; a
    choice of the port, for a deterministic objective; without the tolerance its solver flips too, at other points than
    MATLAB's). **So `lik_init = 4` on SW2007 without measurement errors can't agree with MATLAB point by point**: 4
    `@test_broken` where MATLAB's base run found a solution. The smoother stops in both. With measurement errors there is
    a solution, the same in both.
  - *`lik_init = 5`, a bug of Dynare 7.2, reproduced*: `dsge_likelihood.m` has `Pstar = Harvey_scale_factor*eye(nunit)`
    (number of unit roots) where `DsgeSmoother.m` has `eye(np)` (size of the state vector). Assigning the stationary block
    makes the matrix grow with zeros: a nonstationary variable gets variance 10 only if it is among the first `nunit` in
    the order of the decision rules, else 0, and if the last ones are nonstationary MATLAB stops on a matrix size
    (Dynare.jl: an error that says why). So with unit roots the value depends on the order of declaration. Meant: 10 for
    every nonstationary variable, as the smoother does. On a stationary model 5 is the default.
  - The inversion filter ignores both but for `qz_criterium`. Both take `kalman_algo` 1, or 2 if asked; with
    `diffuse_filter` or `kalman_algo` 3 or 4 they become `lik_init = 3` (dynare_estimation_init.m).
  - *Measured-noise criterion, by cause*: the piecewise filter from the solution of the Riccati equation (every point,
    Dynare's solver and the substitute: `R Q R'` is singular without measurement errors); the variances of the OccBin
    smoother with `lik_init = 5` on NKM with a unit root (initial variance 10, as `lik_init = 2`).
  - Default path (`lik_init = 1`): the same bits before and after (502,531 numbers of SW2007 and NKM objectives and 3
    smoother runs; the agent's comparison), and no measurable change of the OccBin objective's time (`benchmark/RESULTS.md`).
  - Not compared with MATLAB (run in Julia only): `estimation` with `mode_compute` 4 and 5, an MCMC and `filter_covariance`
    with 4 and 5. Not tested: `loglinear`, `forecast`, `bayesian_irf` with them; two unit roots. `calib_smoother` after
    `estimation(lik_init = 4 or 5)`: ported 2026-12-25 (`test/parity/lik_init45/test_lik_init45_calib.jl`, 475 checks; fixtures
    from the Mac Pro, where Dynare's Riccati solver loads, as for the rest of the folder). MATLAB's `calib_smoother` is then the smoother of the
    estimation (`options_.lik_init` persists), to the last bit with the same sample; linear models and OccBin (piecewise
    smoother, inversion filter), with `filter_step_ahead`, `filter_covariance`, `filter_decomposition`, `smoother_redux`,
    `kalman_algo = 2`, `filter_initial_state`, `parameter_set`; also `shock_decomposition`. `diffuse_filter` and
    `kalman_algo = 3` turn 4 and 5 into 3, for the next command too. Where the Riccati equation has no solution it stops, as
    the estimation's smoother. With 5 the smoother gives every nonstationary variable the variance 10 (the likelihood's bug
    with 5 is not in the smoother). Errors: `kalman_algo = 4` without OccBin; trends with `lik_init` 4 or 5;
    `filter_covariance`, `filter_decomposition` and `filter_initial_state` with OccBin, as with `lik_init = 1`.
    **Behaviour that changes for users:** `smoothed_state_uncertainty` of an `estimation` command now holds for the
    `calib_smoother` commands after it, for every `lik_init`, as in MATLAB; and a plain `calib_smoother` without OccBin after
    an estimation with the diffuse filter runs the diffuse smoother (it raised "lik_init = 3 is not supported yet").
    Differences left: MATLAB also keeps `filter_step_ahead`, `filter_covariance`, ... of the estimation command, Dynare.jl
    only `smoothed_state_uncertainty`; without OccBin, `calib_smoother` with the diffuse filter computes no
    `state_uncertainty` even if the estimation had the option (no message); with the inversion filter MATLAB leaves
    `oo_.occbin.smoother.regime_history` at that of the estimation, Dynare.jl stores that of `calib_smoother`.
- **`noprint` persists** (2026-12-24, `test/parity/noprint`, 90 checks; `persistent_noprint!`, `current_noprint`, `set_noprint!` in
  `src/small_commands.jl`). `context.workspaces[:noprint]` is MATLAB's `options_.noprint`: `steady`, `check`, `stoch_simul`,
  `simul`, `perfect_foresight_solver` and `perfect_foresight_with_expectation_errors_solver` set it with `noprint` (the last
  four set it back with `print`), and so does a line `options_.noprint = true;` (or `false`, `0`, `1`) of the `.mod` file; the
  commands that follow read it, the tables of the MCMC diagnostics and the smoother's error 422 included. Not ported, because
  the commands are not: `osr`, `ramsey_policy`, `discretionary_policy`, `heterogeneity_simulate` set it in MATLAB too.
  **Known difference, kept (3 `@test_broken`)**: with `noprint` MATLAB raises no error when `steady` finds no steady state, or
  `stoch_simul` or the starting value of `estimation` violates the Blanchard-Kahn conditions (`print_info.m` does nothing): the
  command returns without results and the run goes on. Dynare.jl raises the error, as before with the command's own
  `noprint`: following MATLAB would hide failures from the user. Also fixed, not tested: `perfect_foresight_solver(print)` on
  the older `scenario!` path switched printing off.
- **Bounds of the estimated parameters and `prior_trunc`** (2026-12-24, `test/parity/prior_bounds/README_trunc.md`,
  `test_prior_trunc.jl`; `mode_search_bounds`, `mcmc_prior_bounds` in `src/estimation/generalized_priors.jl`). The default of
  `prior_trunc` in MATLAB 7.2 is 0, not 1e-10 (`default_option_values.m` line 508; 1e-10 with the slice sampler, and in
  `method_of_moments`), so no bound of the default path changes. The option stays in force for later `estimation` commands
  (`options_.prior_trunc`). Two sets of bounds: search = `prior_bounds(prior_trunc)` cut by `estimated_params`; prior =
  `prior_bounds(prior_trunc)`. Three places of Dynare.jl used other bounds than MATLAB, also without `prior_trunc`, and changed:
  (1) **MCMC proposals** are rejected outside the search bounds. `posterior_sampler_iteration.m` reads
  `sampler_options.bounds`, set by `dynare_estimation_init.m` line 576 (`check_posterior_sampler_options.m` line 52) before
  `set_mcmc_prior_bounds.m` runs, and never replaced. The manual (`LOWER_BOUND`: "no consequences for the MCMC") and a
  comment in `dynare_estimation_1.m` ("lb and ub must only be operational during mode-finding") say the opposite: the code is
  followed (CLAUDE.md section 4), checked by a replay with MATLAB's random numbers (in the MATLAB run `pt_small 0`, 127 of the
  194 proposals rejected without a likelihood are inside the priors' bounds and outside those of `estimated_params` only).
  **Behaviour that changes for users**: posterior draws change where the posterior has mass outside the bounds of
  `estimated_params`.
  (2) **Hessian after the mode search**: the objective is `Inf` outside the search bounds (`dsge_likelihood.m`), so a mode
  closer to a bound than the step of the finite differences has no standard deviations and a NaN Laplace approximation, as in
  MATLAB; before, Dynare.jl evaluated the posterior beyond the bounds of `estimated_params` and gave finite numbers.
  (3) **Message** of the starting-value check: MATLAB's order of the parameters, and its other wording with a correlation.
  Unchanged: `mode_compute!` (Optim) and `rwmh_compute!`, which have no counterpart in MATLAB, use the prior's support whatever
  `prior_trunc` is.
  Left, not tested: with OccBin's inversion filter MATLAB hands `prior_bounds(prior_trunc)` to the smoother
  (`save_display_classical_smoother_results.m`, `evaluate_smoother.m`), which then fails (code 41, 42) at a point outside;
  Dynare.jl's smoother has no bounds. With `mode_compute = 4` on `pt_small` csminwel ends elsewhere than MATLAB's (minus log
  posterior -133.7546 against -133.0093 without truncation; cause not looked for; printed, not tested); newrat's end points
  agree to 1.2e-4. The MCMC replay on NKM uses `mh_jscale = 0.2`: at 0.5 one rejected proposal with a log posterior of
  -481464 differed from MATLAB's by 6.6e-7 relative (an ill-conditioned point, MATLAB's own movement there not measured).
  From reading only: `set_mcmc_prior_bounds.m` uses `M_` and `estim_params_`, which are not in its scope, in its error message
  for a mode outside the bounds (the starting-value check stops first).
- **Prior parameters `p3`, `p4` of `estimated_params`** (done 2026-12-24, `test/parity/prior_bounds`, `src/estimation/generalized_priors.jl`;
  found 2026-12-23 on `corr e, u, 0.1, BETA_PDF, 0, 0.3, -1, 1;`, which stopped Dynare.jl). What MATLAB 7.2 does, and Dynare.jl now too:

  | Shape | `p3` (default) | `p4` (default) | Dynare.jl before | Dynare.jl now |
  |---|---|---|---|---|
  | beta | lower bound (0) | upper bound (1) | error | `GeneralizedPrior(Beta, p3, p4)` |
  | gamma | shift (0) | ignored | error | `GeneralizedPrior(Gamma, p3, Inf)` |
  | normal | lower bound, density not rescaled | upper bound | bounds of the parameter; draws not cut | draws outside are drawn again too |
  | inverse gamma 1 | shift (0) | ignored | error | `GeneralizedPrior(InverseGamma1, p3, Inf)` |
  | uniform | lower bound | upper bound; both, or else ignored | both used only without mean and std; no error otherwise | MATLAB's rules and errors |
  | inverse gamma 2 | shift (0), scale from the unshifted mean | ignored | error | the same scale |
  | Weibull | shift (0) | ignored | as MATLAB | unchanged |

  With default `p3`, `p4` the priors are the same objects as before (`Beta`, `Gamma`, ...), also an inverse gamma 1 prior with a large shape parameter. `mean`, `std`, `var` of a `GeneralizedPrior` return the declared values (MATLAB's
  `bayestopt_.p1`, `p2`: starting value, proposal covariance, tables). The pinned preprocessor and the stock 7.2 binary treat
  `p3`/`p4` alike (the test runs with both).
  - **MATLAB bug, reproduced: the shifted inverse gamma 2 prior has the wrong mean** (run in 7.2: `INV_GAMMA2_PDF, 0.5, 0.2, 0.1` gives
    `p6 = 5`, `p7 = 12`, mean 0.6). `inverse_gamma_specification.m`, type 2: `s = 2*mu*(1+mu2/sigma2)` uses `mu`, not `mu - lb`.
  - **MATLAB bug, reproduced: log density 1 of a Weibull prior of shape 1 at its lower bound** (`lpdfgweibull.m`, `ldens(jdx) = 1.0`; run).
  - **MATLAB bug, not reproduced: message of the inverse gamma priors with mean <= p3** (arguments of `error` in the wrong order, and
    the name always emptied; run). Dynare.jl prints the message it means (3 `@test_broken`). `p3 > p4` for a uniform prior: MATLAB
    stops later, on the starting value; Dynare.jl says what is wrong (1 `@test_broken`).
  - **Inverse gamma 1 with a tiny standard deviation**: `nu` is ill conditioned (mean 1, std 0.01: MATLAB's is 1.45e-8 relative
    from a 256-bit solution, `test/parity/prior_bounds/check_nu_bigfloat.jl`). Prior `i8` of the test is listed as ill conditioned
    and compared with the measured-noise criterion: MATLAB's own `nu` moves by 1.7e-4 when the prior's mean and standard deviation
    are nudged by 1e-13 (`make_noise.m`, `fixtures_noise.csv`). Dynare.jl's `nu` is 3.7e-6 from MATLAB's on the M4 and 1.7e-4 on
    the 2013 Mac Pro (Julia 1.13 and 1.10): there 17 checks missed the plain 1e-9 in the first full run of the batch, all inside
    the measured noise (largest gap a tenth of the bound).
    **Side effect on mode searches**: the starting values and the log prior of inverse gamma 1 parameters moved in their last
    digits (NKM: start 0.005 became 0.00499999999999999, the mean computed from the solved hyperparameters; MATLAB starts from
    the declared mean), and newrat on the OccBin objective, which has jumps, takes another path: the `estimation` command on NKM
    now ends at 1695.95 (M4), 1696.00 and 1695.98 (Mac Pro, Julia 1.13 and 1.10) instead of 1696.16, 1695.53 and 1692.77, above
    MATLAB's 1693.55 on the three; the `@test_broken` for Julia 1.10 on x86_64 in `test_occbin_estimation.jl` is a `@test` again.
    Since 2026-12-24 (later the same day) the search starts from the declared mean, bit for bit as MATLAB: next item. Above `nu = 200` Dynare.jl stopped before (root searched in `alpha` in
    (1, 100)); the search is now MATLAB's (`inverse_gamma_specification.m`), for every inverse gamma 1 prior.
  - **Declared prior moments** (2026-12-24, `test_declared_moments.jl`; `declared_prior_moments`): MATLAB keeps the mean and the
    standard deviation of each prior as written in the `.mod` file (`bayestopt_.p1`, `p2`; for a uniform prior given by `p3`, `p4`
    those of `uniform_specification.m`) and uses them for the starting value, the `prior_variance` proposal covariance,
    `mode_check`, the MCMC table and `parameter_set = prior_mean`. Dynare.jl computed them back from the distribution, which
    differs in the last digits for some shapes; they are now stored (two new last fields of `EstimatedParameters`,
    `declared_mean` and `declared_std`) and equal MATLAB's with `==` for the 95 priors of the fixtures. `calib_smoother` and
    `conditional_forecast` with `parameter_set = prior_mean` use them too (no test of their own with such a prior).
    **Behaviour that changes for users**: a context saved (`.jls`) by an earlier version can't be read any more; `mode_file` and
    `deserialize` stop with a message that says so (tested). End points of mode searches moved in their last digits or, on the
    OccBin objective, more: the `estimation` command on NKM ends at 1695.49 (M4), 1696.22 and 1696.05 (Mac Pro, Julia 1.13 and
    1.10), above MATLAB's 1693.55 on the three (`test/parity/occbin_nkm/README.md`).
  - **Distribution function of `InverseGamma1`** (fixed 2026-12-24): `cdf`, `ccdf` and their logarithms used `sqrt(x)` where `x^2`
    belongs (X = sqrt(Y), Y inverse gamma). Checked in `prior_bounds` against MATLAB's 5% and 95% quantiles (`prior_bounds.m`) and the
    numerical integral of the density. Nothing in `src/` or `ext/` called it, so no earlier result was wrong; `quantile` was right.
  - **Mean of `InverseGamma1`** (fixed 2026-12-24, `src/distributions/inversegamma1.jl`): `gamma(α - 1/2)/gamma(α)` was NaN above
    α = 171 (a standard deviation small against the mean); the ratio is taken from `loggamma` there, and unchanged below (the same
    bits). Checked in `prior_bounds` against the two declared moments (not a MATLAB fixture).
  - **Densities on the bounds**: Distributions.jl gives a finite or infinite density at 0 for a shape parameter of 1 or less; MATLAB's
    is zero. `prior_logpdf` follows MATLAB in the log prior and in the initial checks (default priors too).
  - **Prior mode** (`prior_mode`; `parameter_set = prior_mode` of `calib_smoother` and `conditional_forecast`): MATLAB's
    (`compute_prior_mode.m`) also where Distributions.jl raises an error (beta or gamma with a shape parameter of 1 or less).
  - **Correlations**: the bounds of the estimation are limited to [-1, 1] as in `set_prior.m`, also when none is given (before, a
    correlation with a normal or uniform prior had the prior's). The MCMC draws its initial points within the prior's bounds and
    rejects proposals outside the bounds of the estimation, as MATLAB's code (entry above).
  - **Not supported or left**: with Optim (`mode_compute!`), untransformed, the
    bounds of a normal prior don't constrain the search (they do with `transformed_parameters = true`). A `p4` that MATLAB ignores
    still counts in its warning for correlations above 1 (`check_prior_stderr_corr_skew.m`: a correlation with a gamma prior and
    `p4 = 1` gives no warning in MATLAB, one in Dynare.jl; case `corr_gamma_p4`, 1 `@test_broken`). `mcmc_diagnostics`,
    `plot_prior_posterior` and `priorprediction` have no test with these priors (`priorprediction` ran once by hand).
  - Dead code, left: `src/estimation/estimated_parameters.jl` and `src/distributions_parameters.jl` are never included;
    `get_transformfrom`/`get_transformto` (`priors.jl`) are never called (the transformation in use is `DSGETransformation`).
  - Behaviour that changes for users: the error messages of the priors are MATLAB's; a standard deviation of 0, and a uniform prior
    with `p3`, `p4` and a mean or standard deviation, are errors, as in MATLAB; a shape-1 prior evaluated on its bound is rejected.
- **Behaviour that changes for users with the initial checks** (2026-12-23): a model with a singular forecast error variance at the starting point stops `estimation` (as MATLAB) where the univariate filter hid it before; `bayesian_irf` or `moments_varendo` with OccBin constraints is an error before the mode search (it was a message after the MCMC).
- **One point of `test/parity/initial_estimation_checks` is listed as ill conditioned** (2026-12-23, the measured-noise criterion): `nkm_negvar2`, full data, PKF (two negative variances; MATLAB's value -242423). Dynare.jl's gap is 6.6e-4; MATLAB's own movement there under the 1e-13 nudges, measured by the folder's script on the M4, is 2.6e-3. A well-conditioned case with two negative variances (`nkm_negvar2s`) passes the plain tolerance. The PKF fixtures of that part use 10 observations (with 120 MATLAB did not finish a negative-variance evaluation in several minutes). The case `singular` rests on a variance that is negative only by rounding in MATLAB (code 45): it may depend on the machine.
- `shocks(surprise, overwrite)`: confirmed again with the 7.2 binary on 2026-12-23 (no `overwrite`
  member in the JSON of surprise shocks; the driver replaces `M_.surprise_shocks`): needs a preprocessor
  change; unchanged.
- Note, not changed: Dynare.jl's `shocks(overwrite)` empties every deterministic shock, including those of
  `shocks(learnt_in=...)` blocks; MATLAB's resets `M_.det_shocks` only (`M_.learnt_shocks` stays). Not
  tested (no fixture combines them).
- **A `shocks(overwrite)` block without measurement-error statements leaves MATLAB's `M_.H = 0` and
  `M_.Correlation_matrix_ME = 1` (1 x 1)** (2026-12-23, 7.2 driver; cases `so_ow_partial`,
  `so_mccandless`): MATLAB reads `H = 0` as no measurement error, as Dynare.jl's zero matrix; but a later
  block's `corr` of measurement errors grows MATLAB's 1 x 1 correlation matrix with zeros on the
  diagonal (`set_all_parameters` then builds `H = D*Corr_ME*D` with zero variances where a standard
  deviation is estimated). Dynare.jl resets it to the identity of the size of `varobs`: not
  reproduced, not tested beyond the 1 x 1 state.
- **Theoretical moments of a model with a unit root: fixed** (2026-12-23, `test/parity/unit_root_moments`,
  found on `test/parity/shocks_overwrite` case `so_mccandless`). Dynare.jl set the rows and columns of the
  nonstationary states to NaN in the solution of the Lyapunov equation (LinearRationalExpectations'
  `extended_lyapd!`), so `aa*Vs*aa'` was NaN for every variable. MATLAB's `lyapunov_symm.m` drops the unit
  roots (modulus above `2 - qz_criterium`) and returns the finite `U2*X22*U2'` and the unit-root Schur
  vectors `u`; `th_autocovariances.m` counts a variable as nonstationary when `abs(ghx*u) >= schur_vec_tol`.
  Ported (`lyapunov_symm!` in the LinearRationalExpectations fork, `lyapunov_symmetric_unit_roots` in
  `src/stoch_simul.jl`); the theoretical variance of `so_mccandless` now passes (`@test`, 1.3e-14). Its
  conditional variance decomposition of `g` stays `@test_broken`: after `overwrite` only `eps_lambda` has a
  variance and `g` doesn't respond to it; MATLAB's 1 is rounding residue over rounding residue (its
  `ghu(g, eps_lambda)` is -1.8e-17, `unit_root_moments/fixtures.csv`, run `ur_mcc`), Dynare.jl's entry is an
  exact 0, so 0/0 = NaN. Largest gaps to MATLAB of the moments (mean, var, correlations, autocorrelations,
  variance and conditional variance decompositions): McCandless 1.3e-14 at order 1 and at order 2 (except
  the mean), 5.8e-14 with `hp_filter` and `bandpass_filter` (variance decomposition), 3.9e-15 for the
  subsets; the small models 0 to 2.3e-15 (`ur_qz_in`); Schmitt-Grohe and Uribe (2003) model 5 3.3e-15
  except the entries below. Decision rules within 8.2e-14 (McCandless), the Lyapunov solver on MATLAB's own
  matrices within 2.3e-15 (`x` and `u*u'`).
- **The order-2 mean of a model with a unit root** (2026-12-23, `unit_root_moments` case `ur_mcc_o2`,
  `@test_broken`). `th_autocovariances.m` solves `(I - ghx(states, :)) \ Ex` with the unit root on the
  diagonal. MATLAB's decision rule has it exactly 1, so the (upper-triangular) matrix is singular: "Matrix is
  singular to working precision", and `oo_.mean` is NaN or -Inf for every variable. Dynare.jl's entry is
  `1 + 2.2e-16`: the matrix is invertible, `Ex` at `m` is about -2.7e11, and the rounding residue (1e-15)
  of the stationary variables' `m` column (and of `ghx(k, m)`) turns it into about 1e-3 of their means
  (`k`: 0.0017 of a correction of 0.0705; the means of `g` and `lambda`, whose `m` column is an exact 0,
  are the lognormal 1.000065 and 1.000513): finite, but not meaningful. **Lead's choice (2026-12-23):**
  kept as it is (MATLAB's computation, rounding on both sides; the alternatives were NaN for the means of a
  model with a unit root at order 2, or dropping the unit-root direction from `Ex`, which MATLAB doesn't do); to report to the user. For an exactly singular matrix
  Dynare.jl now returns what MATLAB's backslash returns instead of raising `SingularException`
  (`matlab_mldivide`: triangular solve or LU without the check), checked on MATLAB's own matrix and
  right-hand side (fixture rows `ex_rhs`, `ex_sol`). The other order-2 moments (variance, correlations,
  decompositions) match.
- **Zero-variance variables: 0/0 against MATLAB's rounding residue** (2026-12-23, `unit_root_moments` case
  `ur_sgu2003`, `@test_broken`). The interest rate `r` of Schmitt-Grohe and Uribe (2003) model 5 is constant;
  MATLAB's decision rule has residue in its row (`ghx` 7.3e-18, `ghu` 1.7e-17), Dynare.jl's exact zeros. Its
  variance is 0 on both sides (MATLAB sets `|v| < 1e-12` to 0), but the autocorrelations involving `r` are
  Inf or -Inf in MATLAB (residue / 0) and NaN in Dynare.jl (0/0), and its conditional variance
  decomposition 1 in MATLAB (residue / residue) and NaN in Dynare.jl. The same as `g` of `so_mccandless`.
- **MATLAB 7.2 bug: `disp_th_moments.m` with only nonstationary variables** (2026-12-23, `unit_root_moments`
  case `ur_mcc_sub_print`). When no requested variable is stationary and the results are printed (no
  `noprint`), `disp_th_moments.m` stops with "Unrecognized function or variable 'ME_present'": it sets
  `ME_present` only inside `if size(stationary_vars, 1) > 0` and reads it to print the conditional variance
  decomposition. Dynare.jl gives the intended result, the moments MATLAB computes with `noprint`
  (`ur_mcc_sub`: every moment NaN, the conditional variance decomposition finite), and doesn't raise the
  error.
- **`compute_variance_decomposition.m` with one shock** (2026-12-23, ported as found): `ones(size(ghu, 1), 1)`,
  one row per endogenous variable (auxiliary variables included) whatever the variable list, and 1 (100 %)
  for the nonstationary variables too. Dynare.jl now does the same (before: one row per requested
  variable). Tested on `ur_sgu2003` (full list); a subset with one shock is not tested.
- **Unit-root moments: not done, not checked** (2026-12-23):
  - `src/stoch_simul_pruned.jl` calls `lyapunov_symmetric` (now `lyapunov_symm!`, no NaN) with the default
    `qz_criterium` at its lines 165 (first-order variance) and 502 (variance decomposition), while its guard
    at line 162 uses the user's `qz_criterium`; a unit root is caught by the guard first (MATLAB errors the
    same way, `ur_mcc_prune`), so only a root between `2 - qz_criterium` and `1 - 1e-6` with a user
    `qz_criterium` below `1 + 1e-6` would see the default threshold. Not changed, not tested.
  - The printed tables are not compared with MATLAB's: Dynare.jl's autocorrelation table shows a variable
    with zero variance (Inf) where MATLAB lists only the variables with variance above 1e-12.
- **Model evaluations that leave the real domain: MATLAB's complex arithmetic** (2026-12-22;
  the user's decision). In MATLAB the log or a non-integer power of a negative number is
  complex and the computation goes on; a result whose imaginary part is exactly zero is stored
  as real, after every operation and when an element is read (`0*h^(1-alpha)` with `h < 0` is
  the real 0). What MATLAB then does, by path (read in Dynare 7.2 and checked by the MATLAB
  experiments of `test/parity/complex_fallback/experiments/`):
  - perfect foresight and the extended path at order 0: the MEX file `perfect_foresight_problem`
    keeps an element whose imaginary part is zero and turns a complex one into NaN (read in the
    MEX source of Dynare master, confirmed on 7.2's MEX file by `exp_mex.m`); `trust_region.m`
    treats NaN as a failed step;
  - stochastic extended path (`ep_problem_1.m`) and the steady-state solvers through
    `trust_region.m`: a complex residual or Jacobian counts as NaN;
  - `newton_solve.m` (`solve_algo` 6, 7, 8) and `solve1.m` (1, 2, 12): the test for complex
    values is unreachable (they test `idNan` twice), so the Newton iterates become complex;
    `evaluate_steady_state.m` then keeps the real part of a steady state with
    `sum(imag(ys).^2) < 1e-7` and returns info 21 otherwise;
  - a `steady_state_model` block: complex parameters give info 23, the residual check uses
    moduli (info 19), then the rule above;
  - first-order solution (`stochastic_solvers.m`, lines 171-183): the Jacobian is accepted when
    every imaginary part is below 1e-15 (its real part is used), otherwise info 6 with
    `info(2) = sum(imag(g1).^2)`.
  Dynare.jl (`src/dynare_functions.jl`): a second copy of the generated model functions in
  MATLAB's arithmetic, made from the same sources when first needed, used only after a real
  evaluation has raised a `DomainError`, so the real path is unchanged (measured cost: 15 to 20 ns
  per call for the two wrappers that gained a `try`; allocations and inferred types unchanged).
  Each caller applies the MATLAB rule of its path. `test/parity/complex_fallback` (105 checks,
  fixtures from MATLAB on the M4); x01 to x03 of the extended path are tested again (paths
  within 2.7e-15, status as MATLAB's: x03 fails in period 12 on both sides); a06 to a08 of
  `steady` are tested; of the fs2000 `mode_check` points with `mst < 0`, the five where MATLAB
  returns a value match it within 7.8e-10 relative and the others are NaN on both sides, except
  the point below.
  **`mst = -1.19`** (point 9 of `fs_mc` and `fs_mc_inf`): MATLAB's base run returns NaN and
  Dynare.jl a finite log posterior (before the fallback both sides gave NaN, Dynare.jl's from
  the `DomainError`). The Jacobian's imaginary parts there are pure rounding (zero in exact
  arithmetic), and the 1e-15 threshold separates MATLAB's 1.33e-15 (info 6, NaN) from
  Dynare.jl's 8.9e-16 on the same entry (same real part to the last bit). MATLAB's complex
  power of a negative number differs in the last bits from Julia's and from the C library's (6
  of 12 sample values agree with the closest formula tried), so this can't be matched bit for
  bit. **MATLAB's own NaN is not determined there:** with every parameter moved by 1e-13
  relative (the perturbation of the measured-noise criterion), all 4 MATLAB runs return a value
  (log posterior about -2927192.12, spread 1.6e-6), and at the other eight
  `mst < 0` points with a NaN base, 1 to 4 of the 4 runs do. **Lead's decision (2026-12-22),
  an extension of the measured-noise criterion** (`measured_noise_nan_check` in
  `test/parity/measured_noise.jl`; `make_noise.m` rows `nan_flips`, `nan_flip_min`,
  `nan_flip_max`): at a listed point where MATLAB's base result is NaN and at least one of its
  4 perturbed runs is not, Dynare.jl may return NaN or a value within
  `10 (hi - lo) + 1e-9 max(1, |lo|, |hi|)` of MATLAB's perturbed range `[lo, hi]`. Listed: this
  point in the two runs; Dynare.jl's value is 6.4e-6 from MATLAB's range (2e-12 relative; bound
  2.9e-3), log posterior and likelihood kernel alike. The file has no `@test_broken` left for `mode_check`
  on the M4. To be reported to the user at the milestone.
  Two points that pass plainly are close to the same edge: `mst = -1.92` (largest imaginary
  part 6.7e-16) and `mst = -0.007` (gap 7.8e-10); they also pass on x86_64 with Julia 1.13.
  **Not done:** `solve1.m`'s complex continuation (Dynare.jl's line-search Newton treats a
  complex value as NaN; no test reaches it); `asin`, `acos`, `acosh`, `atanh` outside their real
  domain (MATLAB returns complex values; Dynare.jl's evaluation fails as before); no fallback
  for the derivatives of order 2 and above, the period-by-period solvers of purely backward,
  forward or static models, the older perfect-foresight code and the global methods. Every
  caller of `get_dynamic_jacobian!` now applies the 1e-15 rule, also the OccBin solver, the
  simulations and the global blocks, where MATLAB may do otherwise (not verified). In the mode
  search a complex Jacobian maps to MATLAB's code 6 with its penalty; the steady-state errors 21
  and 23 fall into the generic code 50 (MATLAB uses `info(2)`; untested). In the stochastic
  extended path the residuals are tested term by term: an imaginary part that would cancel
  between nodes in MATLAB's sum gives NaN in Dynare.jl. Not measured: the compile time of the
  first fallback on a large model.
- **`extended_path` at order 0: MATLAB's homotopy returns a partial-shock path** (2026-12-21;
  kept by the user's decision of 2026-12-22; the three cases it had broken, x01 to x03, are
  tested again since the complex-arithmetic fallback, entry above). When the
  first solve of a period fails, MATLAB runs `extended_path_homotopy.m`, which on success keeps
  the solution of its last step *before* the full shock, so that period's path belongs to a
  smaller shock. Dynare.jl used the homotopy of `perfect_foresight_solver` there (the full
  solution); it now ports MATLAB's routine as it is, with a warning whenever it supplies a
  period: case x29 (`ep_rbc.mod`, a homotopy that succeeds) matches MATLAB to 1.1e-14 with it
  and would not with the old fallback. The price: x01 and x03 (and x02, order 1) run on
  `pf_rbc.mod`, where the extended path has `A = 0` in every period; MATLAB's solver steps reach
  `h < 0`, where `0*h^(1-alpha)` is real in MATLAB (complex times zero) and a `DomainError` in
  Julia, so Julia's first solve fails in periods where MATLAB's succeeds, the homotopy takes
  over, and the paths differ (0.37 on `k`; they agreed to 3e-4 with the old fallback, by the
  accident that it found the full solution). The alternative, keeping the old fallback, passes
  x01 and x03 and fails x29. Resolved 2026-12-22 by the complex-arithmetic fallback: Julia's
  first solve now succeeds where MATLAB's does.
- **MCMC options, MATLAB's code against its manual or its intent** (2026-12-21, ported as they
  are; details in `test/parity/mcmc_options/README.md`): in `calibrate_mh_scale_parameter.m` the
  correction can stay at 0 once the scale reaches 0; the "too many sub_draws" check of
  `set_number_of_subdraws.m` multiplies by the number of chains twice;
  `prior_posterior_statistics.m` compares `sub_draws` with the kept draws of one chain, so with
  several chains and the default the draws are a random sample with replacement; `PosteriorIRF.m`
  always sub-samples; `PointForecastME` uses `chol(H)` in a way that gives the covariance `H`
  only for uncorrelated measurement errors.
- **Saved contexts and MCMC files** (2026-12-21): `MHChains` and `PosteriorSmootherResults` gained
  fields, so contexts saved earlier that hold MCMC results may not deserialize; every MCMC
  rewrites its chain file at each save (every 1000 draws), a quadratic cost for very long
  chains that has not been measured.
- **Exogenous steady state: the values of `initval` were reset to zero** (found by the DSGE_mod
  sweep, fixed 2026-12-21). `compute_stoch_simul!` (an upstream line of 2023), the likelihood,
  the prior predictive code and the OccBin filters and smoother set the exogenous steady state
  to 0 before computing the steady state and the derivatives; MATLAB uses
  `oo_.exo_steady_state`, the values of `initval` (resol.m, stochastic_solvers.m,
  dynare_resolve.m). The resets are removed. `test/parity/steady_check`, cases z01 to z09
  (`make_fixtures_exo.m`): steady state, `oo_.exo_steady_state`, residuals and decision rules
  of a model with non-zero exogenous values, also after a deterministic `shocks` block and
  after a perfect-foresight run. **After `endval`, `stoch_simul` solves at the terminal steady
  state**, as MATLAB (its `oo_.steady_state` and `oo_.exo_steady_state` are then the endval
  side): before, Dynare.jl solved at the initial one (decision-rule gap 0.34 in case z05); cases
  z05 and z10 to z14 (`endval` with `steady` before, between and after the blocks, order 2).
  78 pass, 3 `@test_broken`: without a `steady` command after the last block (z03, z10, z11)
  MATLAB keeps the block's values in `oo_.steady_state` and puts the steady state that
  `stoch_simul` computes only in `oo_.dr.ys`; Dynare.jl has one place and stores the computed
  one (the rule and `dr.ys` match). Upstream gives no reason for the resets (commits of 2021
  and 2023); a deterministic `shocks` block leaves the exogenous steady state alone in both
  programs, and a `.mod` file can't hold both `perfect_foresight_solver` and `stoch_simul`.
- **Parameters a `.mod` file never sets are NaN** (2026-12-21), as MATLAB's `M_.params`; Dynare.jl
  left them uninitialised (arbitrary values such as 2.4e-314).
- **Fork revisions and stale manifests** (2026-12-21). When the revision of a `[sources]` entry
  changes but the package's version number does not, `Pkg.resolve()` keeps the old source tree
  under the new revision in an existing `Manifest.toml` (seen with QuasiTriangular: the manifest
  named the fork's revision and held the registered package's tree, so order 2 failed in that
  checkout). The two forks now carry development version numbers (QuasiTriangular 0.2.2-DEV at
  `4bec403`, then 0.2.3-DEV; KOrderPerturbations 0.1.3-DEV; KalmanFilterTools 0.1.8-DEV). An existing checkout needs its manifest refreshed
  once after pulling. On Julia 1.12 `Pkg.update(["QuasiTriangular", "KOrderPerturbations"])` does
  it. **On Julia 1.13.2 that call does the opposite** (Mac Pro, 2026-12-21): it rewrote
  `Project.toml`'s `[sources]` from the stale manifest (QuasiTriangular back to the old
  revision, KOrderPerturbations back to the registered package), and `Pkg.test()` then ran
  order 3 without the solver. What worked there: restore `Project.toml` with git, then
  `Pkg.add` of the two packages with `url` and `rev` as in `[sources]` (or delete
  `Manifest.toml` and instantiate). Check with `Pkg.status()` that both show their URL and
  the `-DEV` version before testing.
- **`stoch_simul`: IRFs now use MATLAB's orthogonalised shocks** (column `i` of the lower Cholesky
  factor of `Sigma_e`, 1e-14 added to the diagonal when it isn't positive definite; a shock with
  `cs(i,i) <= 5e-7` gets no IRF). Before, Dynare.jl shocked each variable alone by its standard
  deviation, so the numbers change for models with correlated shocks. `test/models/example1`
  has `corr(e, u) = 1`: MATLAB and now Dynare.jl compute IRFs for `e` only (checked in MATLAB
  7.2; the check in `test/runtests.jl` was changed from 2 shocks to 1).
- **`stoch_simul` with `periods <= drop`: a deliberate difference.** MATLAB prints "STOCH_SIMUL
  error: The horizon of simulation is shorter than the number of observations to be dropped" and
  leaves the command (no simulation, no moments, no IRFs). Dynare.jl prints the message, keeps the
  simulation and the IRFs, and computes no simulated moments, because existing models read the
  simulation afterwards (`test/models/example3report`: `periods=100`, default `drop=100`, then
  `simulation(1)`).
- **`stoch_simul(dr=aim)`**: the pinned preprocessor rejects it with a syntax error (MATLAB 7.2
  accepts it); the option `aim_solver` raises an error in Dynare.jl.
- **Array literals and Julia versions** (2026-12-21): `[a  .-S; ...]` (two spaces, a broadcast
  unary minus) is parsed as two blocks by Julia 1.12 and as `a .- S` by Julia 1.13. It made
  `compute_Pinf_Pstar` fail on the Mac Pro (SW2007 with the diffuse filter) while passing on
  the M4; the blocks are in parentheses now. No other literal of this kind was found in `src/`
  (searched for a sign glued to the next token inside brackets).
- **Full test suite on the Mac Pro** (x86_64, Julia 1.13.2, 4 threads, `1733551`, 2026-12-21,
  with `/Library/TeX/texbin` on the `PATH`, which an ssh session lacks and the report example
  needs): all 42 parity suites pass with the M4's counts, except the known differences of that
  machine (newrat 48 pass + 7 broken, csminwel 65 + 1, `stoch_simul` 1018 + 1 broken: the
  x86_64-only kurtosis case below); the example-model block runs, and the run ends at the
  sparse-grid error as on the M4. The first run at `3e05672` found the Julia 1.13 parsing
  difference above. The phase 4 perfect-foresight cases take 12 minutes there (under 2 on the
  M4).
- **`stoch_simul` on x86_64: one check above the tolerance** (Mac Pro, Julia 1.13.2, `43ba5f4`,
  2026-12-20; the fixtures are from MATLAB on arm64): caldara2012, `d_b2_o1_hp`, kurtosis of the
  HP-filtered simulated series, gap 1.5e-9 (5.4e-10 on the M4); the other 818 checks pass there.
  Not explained beyond a suspicion (rounding that differs between the two machines, in the
  least well determined number of that stage: skewness 6.9e-10, variance 5.8e-14 there). Since
  2026-12-21 that one comparison is `@test_broken` on x86_64 only, with a bound of 1e-8 beside it;
  on arm64 it is tested at 1e-9 as before.
- **`stoch_simul` fixtures**: `fixtures_rbc_loglinear_stoch_simul_paths.csv` has no rows (the
  shocks of `b2_o1_loglinear` weren't recorded), so simulated moments with `loglinear` have a
  smoke test only.
- **Preprocessor (pinned jll) rejects three perfect-foresight options that 7.2 accepts**:
  `endval_steady_nocheck`, `allow_nonfinite_values` and `preconditioner=` (cases s07, o31, o40-o44
  of `test/parity/perfect_foresight` are `@test_broken`). Part of the phase 0 preprocessor decision.
- **`lmmcp` problems above 300 unknowns** needed a PATH licence: PATHSolver's free licence stops
  there, MATLAB uses its own LMMCP solver (cases o52, g04 `@test_broken`; Stock_SIR_2020 and
  Gali_2015_chapter_5_commitment_ZLB of DSGE_mod). [Resolved 2026-12-27: MATLAB's LMMCP solver is ported, no limit; g04 stays
  `@test_broken` for another cause, see "`g04`, Stock_SIR_2020".]
- **Complementarity conditions written with `_|_`** (7.x JSON `complementarity_condition`) were not
  read by `get_mcps!` (only the old `mcp` tag was), so `lmmcp` ignored those bounds; fixed
  2026-12-20.
- **Steady state: the default solver changed** (2026-12-20) from NonlinearSolve to the port of
  MATLAB's `trust_region.m` with its block decomposition, everywhere a steady state is solved
  numerically (`steady`, inside `stoch_simul` and estimation). NonlinearSolve is still used when
  `method` or `nonlinear_solve_algo` is passed to the Julia API. A failed steady state raises
  `DynareSteadyStateError` (it was swallowed before). A model with a MATLAB `<model>_steadystate.m`
  file raises an error asking for a `steady_state_model` block.
- (Resolved 2026-12-22) **`steady` with `solve_algo` 6, 7, 8** (cases a06-a08): MATLAB's Newton
  passes through complex values and ends on the trivial root (verified by `exp_newton.m`);
  Dynare.jl follows it in MATLAB's complex arithmetic and the cases are tested. The `check`
  after them starts from a randomized guess on both sides (other draws): its eigenvalues are
  not compared.
- **Perfect foresight, `tolf = 1e-10`** (t_s04, t_g01): fixed 2026-12-21. MATLAB's direct solve
  fails there because `lin_solve.m` returns a zero step once `norm(res) < sqrt(eps)` (the
  residual sticks at 4.65e-9 and 2.86e-10), and the homotopy takes over (20 and 3 iterations).
  Dynare.jl's Newton step now does the same and the two cases are tested.
- **`initval_file(nobs = ...)`** follows MATLAB 7.2's code, not the manual: "Assertion failed."
  unless `first_obs`, `last_obs` and `nobs` are all given and consistent (`histvalf_initvalf.m`
  asserts the caller is `'INITVAL'` and is called with `'INITVALF'`).
- **`lmmcp`**: PATH against MATLAB's LMMCP solver, so paths and `error` agree to the solvers'
  accuracy only. MATLAB's second, wrongly indexed masking of the residuals
  (`solve_stacked_problem.m:115`, several bounded variables) is not reproduced (read, not run).
  After a PATH failure the path stays at the starting values; MATLAB keeps LMMCP's last iterate
  (not run). [Resolved 2026-12-27: the same solver as MATLAB's (`src/perfectforesight/lmmcp.jl`); the second, wrongly indexed
  masking is now reproduced, since `error` is the number MATLAB reports and it is MATLAB's only with it (`zlb_both`, `zlb_three_10`);
  after a failure the solver's last iterate enters the homotopy, as in MATLAB.]
- **Cycle reduction**: the rules of MATLAB's MEX (source not installed) are inferred from runs.
  The Julia kernel's convergence test sums absolute values where MATLAB uses the 1-norm, so near
  the tolerance it may stop a step later (no case shows it). The NaN/Inf branch (error 402) has
  no case. `localapproximation!`'s default cycle-reduction tolerance changed from 1e-8 to 1e-7.
- **`extended_path`**: order 0 only; MATLAB's `extended_path_homotopy` is replaced by the
  perfect-foresight homotopy (x03: MATLAB fails in period 12, Dynare.jl converges; the columns
  MATLAB computed match within 4.1e-6).
- **Native statements can break later models in the same Julia session**: a native statement
  defined a global `values` in the `Dynare` module and every later model in that process failed
  (seen in the DSGE_mod survey; not fixed).
- **The `test/` environment (`julia --project=.` in `test/`) is not the `Pkg.test()` sandbox**: its
  own Manifest resolved the registered KalmanFilterTools 0.1.6, without the fork pinned in the
  root `[sources]`, so `test_sw2007.jl` failed there on `State_uncertainty` (gap 1e3) while it
  passes under `--project=..` and in `Pkg.test()`. Run single test files with `--project=..`.
- **`calib_smoother` and the shock decompositions, MATLAB's code against its manual and its own
  messages** (2026-12-20):
  - "You must run 'stoch_simul' first" never triggers in MATLAB: `evaluate_smoother.m` calls
    `dynare_estimation_init.m`, which sets `oo_.dr` (fixtures `sw_sd_calibration`,
    `fs_sd_calibration` ran without `stoch_simul`). Dynare.jl's smoother solves the model itself.
  - `parameter_set`: the manual says the chosen set persists for later commands; in the code it
    does not. Dynare.jl follows the code (the context's parameters are restored).
  - `realtime_shock_decomposition`: the default `presample` is 1 in the code.
  - Not modelled: MATLAB's `options_.nobs`/`first_obs`/`parameter_set` set by a decomposition
    command persisting into later commands (only `estimation` and `calib_smoother` set the sample).
  - A saved context from before these commits will probably not deserialize (new fields in
    `Work` and `EstimationResults`).
- **Pinned preprocessor and the smoother and decomposition commands**: it rejects `kalman_algo`,
  `kalman_tol`, `use_univariate_filters_if_singularity_is_detected` and `forecast_type` in
  `shock_decomposition` (`kalman_algo` also in `realtime_shock_decomposition`),
  `use_univariate_smoother_if_singularity_is_detected` in `calib_smoother`, and
  `use_shock_groups=default`; `graph_format` accepts only eps, pdf, fig, none; `colormap=jet`
  and a negative bound on a `corr` line of `estimated_params_bounds` produce invalid JSON; the
  JSON has no `epilogue` block (so `with_epilogue` cannot work). Since 2026-12-22 the JSON
  reader repairs `colormap=jet` and the unquoted bound, and the stock 7.2 binary also rejects
  `use_shock_groups=default`, `kalman_algo` in `realtime_shock_decomposition` and the
  `graph_format` values png and svg: those are not gaps of the pinned build (option table).
- **`test/models/stochastic_trend_drift.mod/calib1.mod` and `stochastic_trend_drift/trend1.mod`**
  (2026-12-21): their static model has no solution (`ypot = ypot(-1) + g`), and MATLAB 7.2 fails
  on it with the same message as Dynare.jl ("Impossible to find the steady state (the sum of
  squared residuals of the static equations is 4.0000)"; `test/parity/trend_models`). The files
  relied on the meaning `nocheck` had before 2026-12-20 (skip the solve) and needed a
  `steady_state_model` block; they also use Dynare.jl-only syntax (`deterministic_trends`,
  `stoch_simul(nonstationary)`) that MATLAB 7.2 can't read. With a block (the copies
  `*_jl_orig.mod` of the parity folder) both run. The `MethodError` they hit before came from
  `remove_linear_trend!` in `src/data.jl` (`detrend_data!` passes its arguments in the wrong
  order): fixed 2026-12-21 (`detrend_data!(data, context, variables; dim, first_period)`,
  `test/test_detrend_data.jl`). The two model files now have the block and run end to end.
- **KalmanFilterTools, univariate diffuse filter and smoother: fixed in the user's fork**
  (2026-12-21, branch `diffuse-univariate-smoother`, version 0.1.8-DEV; checked line by line
  against matlab/kalman/missing_DiffuseKalmanSmootherH3_Z.m and H1_Z.m). With more observed
  variables than unit roots MATLAB switches to its univariate diffuse smoother; in
  KalmanFilterTools that branch computed the smoothed shocks of the diffuse periods from a
  vector the step had already overwritten (period 2 got period 1's shocks: gap 0.93 on
  `test/parity/trend_models`), applied `T'` to `r` and `N` only in the last diffuse period, had
  a wrong sign and a wrong index in `N2`, and its variant without the N matrices stopped with a
  `DimensionMismatch`. In the filter: the innovations of the univariate diffuse step went to
  column 1 in every period, `H[i]` was read for `H[i,i]`, and the multivariate diffuse step got
  the whole `H` when observations were missing (an `ArgumentError`). The fork's new test (82
  checks: smoothing identities, the two variants against each other, the limit of an ordinary
  smoother with a large initial variance) fails on each of these at the previous revision. In
  Dynare.jl only `trend_calibsmoother!` calls the changed functions, so no other result moves.
  `get_Valpha!` and `update_N2!` used `N1` where MATLAB has `N1'` (state variances of the diffuse
  periods): fixed 2026-12-24. Fixed 2026-12-24 (second batch, fork commit `064313f`, new `test_diffuse_variance_selection.jl`, 1018 checks), none of
  it reached by Dynare.jl's commands: the `N_1` bug of the univariate recursions where `Finf = 0` (see "Diffuse smoother,
  periods with `Finf = 0`"); a selection vector for `Z` with missing observations (it stopped with "UndefVarError: `Z`",
  and behind that three helper functions kept old values and the univariate steps read the wrong matrix): it now agrees
  with the selection matrix (test at 1e-10; equal bits on the M4), also with a selection vector per period;
  `kalman_filter!` without `kalman_tol` read the wrong rows of `Z` at a near-singular `F` with missing data; the log
  likelihood returned by `kalman_filter!` and by the diffuse filter and smoother contained uninitialised memory with a
  period without observations or a singular `Finf` (Dynare.jl ignores that value).
  **Still open in the fork:** `diffuse_kalman_smoother!` uses one threshold (1e-8) on `Finf` and `Fstar` in its univariate
  step where MATLAB has `diffuse_kalman_tol` (1e-6) and `kalman_tol` (1e-10); Dynare.jl reaches it through
  `diffuse_smoother_results` (`calib_smoother` with trends, unit roots or `diffuse_filter`; the smoother of `estimation`
  with the diffuse filter, without OccBin), and the user's two tolerances don't reach that step. It matters only in a
  diffuse period whose `Finf` is singular but not zero. Measured on a two-state model: with `Fstar` between 1e-10 and 1e-8
  where `Finf = 0` (one-step standard deviations of 1e-5 to 1e-4, no measurement error) the fork skips an observation that
  MATLAB uses, and the smoothed variables miss the data by 2.9e-6 (the fork is wrong there); with `Finf` between 1e-8 and
  1e-6 the two differ by 4.5e-5 and it is MATLAB's result that misses the data. Proposed: both tolerances as keywords of
  `diffuse_kalman_smoother!`, passed by Dynare.jl. Also seen from reading, not run, and not reached by Dynare.jl: `Vepsilon`
  is not computed in the univariate diffuse step; `kalman_smoother!` without `kalman_tol` has no backward step for a
  near-singular `F`; `diffuse_kalman_likelihood` and `fast_kalman_likelihood` look broken with missing observations.
- **`dynare()` without `stoponerror` swallows errors**: a preprocessor error, or an error in a
  statement, is printed and `dynare()` returns without raising (existing behaviour; the tests use
  `stoponerror`). A user who misses the message gets an incomplete context. To decide: make
  errors raise by default (a change of public behaviour: ask the user).
- **OccBin smoother, deliberate differences from MATLAB's code** (none changes a stored result):
  in the passes with given regimes, MATLAB runs an OccBin simulation per period for the 2..k-step
  forecasts and then discards them (the stored ones are the realtime pass's); Dynare.jl computes
  linear forecasts there, so a failure of one of those simulations, which stops MATLAB with an
  error, cannot occur. The fallback's extra solver run (`maxit = 1`), which only feeds
  `oo_.occbin.smoother.simul`, is skipped; `T0`/`R0`/`C0`, `simul.piecewise`, `P`/`PK` and
  `decomp` are not stored. MATLAB quirks that are mirrored: the OccBin Kalman update of the
  smoother (`kalman_update_algo_3`) uses `likelihood.max_number_of_iterations` and
  `filter.periodic_solution`; the simulation after the conditional smoother starts from the
  realtime pass's initial state; when the conditional smoother converges, the state uncertainty
  comes from a pass with the unconditional initial variance; updated, filtered and k-step
  variables always come from the realtime pass, even a failed one.
- **KalmanFilterTools 0.1.6, smoothed state variance, fixed in a fork:** `kalman_smoother!`
  computed `Valpha_t = P_t - P_t N_t P_t` instead of `P_t - P_t N_{t-1} P_t` (Durbin and Koopman
  4.44) and returned the predicted variance `P_T` in the last period (fs2000: 0.31 against
  MATLAB's 1.1e-4 for `k` in period 192; 0.2% off in period 1). Upstream master has the same
  code.
  - Fix: fork `hirothreading/KalmanFilterTools.jl` (user's go-ahead, 2026-12-20), branch
    `smoothed-state-variance`, commit `a8f919e` (version 0.1.7-DEV), with a test against exact
    Gaussian conditioning (`test/test_smoother_variance.jl`: the 12 variance checks fail before
    the fix, all 24 pass after; the fork's own suite passes).
  - Wired in `Project.toml` through `[sources]`, pinned to `a8f919e`, with the same limits as the
    LRE fork above (Julia >= 1.11; only Dynare.jl's own project and `Pkg.test()`; the `test/`
    environment still resolves the registered 0.1.6). With it, `smoothed_state_uncertainty`
    matches MATLAB to 2.3e-12 (`test/parity/smoother`).
  - The clone used to make the fix is `sibling-packages/KalmanFilterTools.jl` (inside this checkout, ignored by git). To change the fork: push
    a new commit to the branch, then update `rev`.
  - Pitfall (Mac Pro, Julia 1.13.2, 2026-12-20): `Pkg.update("KalmanFilterTools")` replaced the
    fork with the registered 0.1.6 in the Manifest, `Pkg.resolve()` kept it, and `Pkg.test()`
    then tested 0.1.6 (the smoother test failed). `Pkg.add("KalmanFilterTools")` followed by
    `Pkg.resolve()` restored the fork (restore `Project.toml` with git if Pkg rewrites it). Check
    with `Pkg.status()` that both forks show their URL before testing.

- **Posterior mode: the `estimation` command now runs newrat** (`mode_compute = 5`, MATLAB's
  default; branch `estimation/newrat`). The paragraph below is about `posterior_mode!` and
  `mode_compute!` (BFGS), which remain available from Julia.
- **Posterior mode: default changed to match MATLAB.** `posterior_mode!`, `mode_compute!` and
  the `estimation` command used to maximize `TransformedLogDensity` (`transformed_parameters =
  true`), which adds the log-Jacobian of the parameter transformation: the mode of a different
  function than MATLAB's `mode_compute`, which maximizes the posterior kernel in the original
  parameters. The default is now `transformed_parameters = false` (branch
  `fix/posterior-mode-default`); on fs2000_rho005 the `estimation` command's mode is within
  0.0054 posterior sd of MATLAB's (the old default was up to 0.65 sd away).
  `transformed_parameters = true` is still available and still maximizes the Jacobian-adjusted
  density; `rwmh_compute!` keeps sampling in transformed coordinates, where the Jacobian belongs
  (the `estimation` command's MCMC now samples in the original parameters, as MATLAB). Remaining differences on the default path:
  - The optimizer is unconstrained BFGS in the original parameters. In MATLAB,
    `dsge_likelihood.m` returns a penalty outside the prior bounds
    (`check_bounds_and_definiteness_estimation`); Dynare.jl relies on the log prior being -Inf
    there.
  - If the Hessian at the end point isn't positive definite, Dynare.jl now warns and continues,
    as MATLAB does (both report a NaN Laplace approximation after newrat). It used to stop with
    an error.
  - On fs2000 (no mode), BFGS stops at a local maximum with `rho` ≈ 0.731 (log posterior
    1231.50), while newrat drifts to the boundary `rho` → 0 (1300.47 and rising).
- **newrat with the OccBin IVF (NKM): where a run ends is a path accident, in MATLAB too**
  (investigation of 2026-12-20 on the Mac Pro, x86_64, MATLAB R2025b and Julia 1.13; this answers
  step 4 of the completion plan: nothing to fix in `newrat.jl` or `ivf.jl`).
  - The IVF log likelihood has jumps of 0.05 to 0.16 wherever the expected length of a binding
    spell changes in some period (the `log|det|` term of the Jacobian jumps; the filtered shocks
    are continuous). MATLAB and Dynare.jl agree on both sides of such jumps to about 1e-12.
  - newrat's finite-difference gradient straddles these jumps. A search then either stops ("no
    further improvement") or crawls along the edge at about 200 evaluations per iteration for
    gains of 1e-5 to 3e-4.
  - MATLAB's recorded stop after 13 iterations (arm64, log posterior 1690.93) is 1.6e-10 away
    from such a jump in `rhos`, with a smooth slope of -138 on the good side: not a mode. MATLAB
    on x86_64 from the same start leaves that trace at evaluation 30, as Dynare.jl does, and was
    still crawling at 1683.69 after 25 minutes (14 iterations, 2760 evaluations).
  - Dynare.jl's runs spread as widely: from 1680.6 to 1692.9 over start points perturbed by
    1e-12, `--check-bounds`, and solver tolerances; MATLAB evaluates their end points within 1e-12.
  - The objective is also noisy at newrat's scale: the IVF's equation solver stops at residuals
    up to `solve_tolf = 1e-5` (MATLAB's value), which moves the objective by more than 1e-5 at
    15% of the points MATLAB evaluated. Tightening it would break parity with MATLAB.
  - Objective parity on MATLAB's 1779-point trace: median gap 3e-12, the largest 3.2e-7 at an
    objective of 8170; error codes equal; the replay test is exact.
  - Guidance: with the IVF, use `mode_compute = 0` and a `mode_file`, as every estimation of
    Dynare's own `NKM.mod` does, or start from the PKF's mode. To cap a search, MATLAB has
    `optim = ('MaxIter', n, 'TolFun', f)` for newrat; Dynare.jl doesn't support `optim` yet
    (phase 1 step 3). Free newrat runs with the IVF are not used as tests or benchmarks.
  - Not established: no run was left to finish, and the earlier 1693.48 on the M4 was not
    reproduced (best seen 1692.92, unfinished).
- **newrat on Smets and Wouters (2007): two local modes; which one a run reaches is a path
  accident, in MATLAB too** (investigation of 2026-12-20 on the Mac Pro, x86_64, MATLAB R2025b and
  Julia 1.13; nothing to fix).
  - The default set-up has two strict local modes: minus log posterior 1527.65819 and 1529.75498
    after Newton polishing, both with positive definite Hessians. They differ mainly in
    `csadjcost` (3.75 against 6.57), `crhob` (0.83 against 0.17), the standard error of `eb`,
    `chabb`, `csigl` and `crpi`. Restarted from either mode, MATLAB and Dynare.jl both stay there.
  - The objective agrees on both full search paths (11,094 MATLAB points and 8,124 Dynare.jl
    points): values within 3.4e-10, per-period vectors within 1.9e-10, error codes and penalties
    equal. Replaying MATLAB's run with its recorded values reproduces its 56 iterations and
    11,094 evaluations exactly (the outer-product Hessian branch on a real objective).
  - The free runs part at the first Newton step: objective gaps of 3e-10 become a 3e-5 relative
    difference in the step. From starts perturbed by 1e-12 or 1e-4, MATLAB ends at the worse mode
    in 4 of 12 runs and Dynare.jl in 11 of 40. From the unperturbed initial values Dynare.jl ends
    at 1529.755 without `--check-bounds` and at 1527.658 with it; MATLAB at 1527.658 on both
    architectures.
  - newrat stops in either mode by its 1e-5 improvement rule with a gradient norm of about 0.65
    left in stiff directions; the spread of end points within a mode is 2.5e-4 in value.
  - So the free newrat end point on this model is not a parity test; instead
    (`test/parity/newrat_sw2007`, MATLAB fixtures from the Apple M4, 2026-12-21; MATLAB's full
    search there: 85 iterations, 17,213 evaluations, minus log posterior 1527.6583): Dynare.jl's
    objective at 478 points of MATLAB's search (every 40th and all 46 with error codes) within
    1.3e-13 relative, error codes and penalties equal; a replay of MATLAB's first 2 iterations
    (MATLAB's values and `mr_hessian` vectors fed in) asks for MATLAB's 689 points in order
    within 1e-13 and ends with MATLAB's iterations, evaluations, exit flag and value exactly;
    restarted at MATLAB's end point, newrat stops by its rule (newrat.m line 246) after 2
    iterations as MATLAB does (improvement 1.65e-5, MATLAB 1.49e-5), and hessian.m's Hessian
    there is within 7.6e-7 of MATLAB's (tolerance 1e-6, as `test/parity/hessian`), the posterior
    standard deviations within 5.3e-7 and the Laplace approximation equal (-1614.312675). For users: compare the log posterior of several starts, or give a `mode_file`.
- **Posterior smoother with OccBin and `smoothed_state_uncertainty`: MATLAB restarts each draw's
  smoother from a random initial state** (prior_posterior_statistics_core.m), drawn from the
  smoothed initial state and its variance. Mirrored (`occbin_random_initial_state_smoother`, with
  a seedable `rng`), so these results are random on both sides and are compared statistically
  (`test_occbin_smoother_mcmc.jl`: 2706 cells, 50 draws, pass if at most 2% of |z| exceed 3 and
  none exceeds 6; found none above 2.33). On NKM the posterior means move by up to 0.02 in early
  periods compared with the run without the option. In the fallback after a failed first try,
  MATLAB assigns the deviation from the steady state where a level is expected (probably a bug);
  mirrored as it is, and not exercised by any fixture draw.
- **`smoother_redux` with OccBin fills `State_uncertainty` only for the variables of the
  restricted state** (10 of 24 on NKM) and leaves zeros elsewhere; the reconstructed variables'
  `Init_State` is the steady state. Mirrored and tested.
- **newrat end points**: Dynare.jl's newrat follows MATLAB's logic exactly (replay test), but the
  two sides stop at different points on real objectives: newrat's finite differences amplify
  objective differences of about 1e-11 (fs2000: end points 9.8e-6 apart in the objective, within
  newrat's stopping rule; NKM with OccBin: 2.6 apart in log posterior, Dynare.jl higher).
  Dynare.jl's own path is just as sensitive: compiled with `--check-bounds=yes` (as `Pkg.test()`
  runs) or without, the objective differs in the last bits and newrat takes a different path
  (fs2000_rho005 from the prior mean: 1307 or 2576 evaluations, end points 0.016 or 0.0016
  posterior sd from MATLAB's; NKM: 4169 or 1522 evaluations, log posterior 1696.158 or 1696.170).
  The parity tests' figures are for `--check-bounds=yes`.
- **Posterior variance at the mode: MATLAB's `hessian.m`** (branch `estimation/mcmc`). After
  newrat, Dynare.jl used FiniteDiff's Hessian; it now computes MATLAB's (same steps, same order of
  evaluations), so the reported standard deviations, the Laplace approximation (now computed and
  printed) and the MCMC proposal covariance follow MATLAB's. `posterior_mode!` and
  `mode_compute!` (BFGS, from Julia) still use FiniteDiff.
  Blanchard-Kahn failures get MATLAB's code (3 or 4) and penalty `info(2)` (branch
  `estimation/bk-penalty`, tested at the four such points of MATLAB's NKM trace). Other
  infeasible points, besides out-of-bounds points and filter failures, get the penalty 0.1;
  MATLAB uses `info(2)` for some (codes 5, 6, 19-26, 81-86).
- **`estimated_params` bounds**: Dynare.jl dropped the bounds given in `estimated_params`; they are kept (`lower_bound`,
  `upper_bound` of `EstimatedParameters`) and used by newrat. The prior parameters `p3`/`p4` are as MATLAB since 2026-12-24
  (entry "Prior parameters `p3`, `p4` of `estimated_params`").
- **Inverse gamma type 1 prior with `std = inf`: fixed.** `inverse_gamma_1_specification` used
  θ = μ²/√π instead of μ²/π (`matlab/distributions/inverse_gamma_specification.m`), so prior means
  and log densities were wrong. Fixed on branch `parity/fs2000-likelihood`, checked by
  `test/parity/fs2000_likelihood`.
- **`datafile=` is resolved against the current directory**, not the folder of the `.mod` file
  as in MATLAB. Not fixed.
- **`test/models/fs2000` has no posterior mode.** Its `rho ~ beta(0.129, 0.223)` prior has an
  asymptote at 0, so the posterior is unbounded at `rho = 0`; MATLAB's newrat stops at
  `rho` ≈ 4e-48 with a singular Hessian. A model property, not a bug; most of Dynare's own
  `tests/fs2000` models use std 0.05, so the mode is tested on that variant
  (`test/parity/fs2000_likelihood/fs2000_rho005.mod`).

- **OccBin estimation JSON (NKM model)**: the jll and the 7.2 preprocessor emit identical
  `occbin_constraints`, `occbin_setup` (`likelihood_piecewise_kalman_filter` →
  `{"likelihood.inversion_filter": false}`, `likelihood_inversion_filter` → `true`) and
  `estimation` statements for `test/parity/occbin_nkm/nkm_*.mod`.

- **`shocks(surprise, overwrite)`**: in MATLAB, `overwrite` replaces the earlier surprise
  shocks; without it, blocks accumulate. Neither the jll nor the 7.2 preprocessor puts the
  `overwrite` flag in the JSON for surprise shocks (checked 2026-12-19), so Dynare.jl always
  accumulates and can't detect the option. Needs a preprocessor change.

- **MCMC of the `estimation` command: now MATLAB's sampler** (branch `estimation/mcmc`,
  `src/estimation/mcmc.jl`). It used to run AdvancedMH in transformed coordinates, which failed
  on TransformVariables 0.8 (below) and differed from MATLAB in several ways. Now, as MATLAB:
  - sampling in the original parameters; the initial points are drawn within the prior bounds
    (`set_mcmc_prior_bounds.m`), and proposals are rejected outside the bounds of the mode search, those of
    `estimated_params` included (since 2026-12-24: entry "Bounds of the estimated parameters and `prior_trunc`");
  - proposal covariance `mh_jscale² × invhess` (the old code scaled the covariance by
    `mh_jscale`, not its square), default `mh_jscale = 2.38/sqrt(npar)` (was 0.2);
  - `mh_nblck = 2` chains by default (was 1), each starting from a draw around the mode;
  - `mh_drop`, posterior statistics and the marginal density as MATLAB computes them.
  These change what `estimation(mh_replic = N)` does in existing `.mod` files: for example
  `test/models/fs2000/fs2000.mod` has `mh_jscale=2.5`, tuned for the old meaning (a factor on
  the covariance, not on the standard deviations). Each chain has its own random stream, seeded
  after the initial points; with several Julia threads the chains run in parallel, each on its
  own copy of the context (as MATLAB's on its parallel pool), with the same draws as one after
  the other (checked with 2 and 4 threads on fs2000_rho005 and NKM with OccBin).
- **MCMC fixed for TransformVariables 0.8** (`rwmh_compute!`, transformed parameters). The delta
  method between the parameters and their transformation (`transform_std`, `transform_variance`,
  `inverse_transform_std`, `inverse_transform_variance`) used `T.transformations` (now `inner`),
  had methods only for the identity transformation, and transformed rows twice instead of rows
  and columns; rewritten from the transformation's log-Jacobian. `run_mcmc` read the global
  `context` for the parameter names. `rwmh_compute!` keeps its conventions (covariance scaled by
  `mcmc_jscale`, one chain by default); its default `mcmc_jscale = 0.0` gives a zero proposal
  covariance and now raises a clear error. With several chains and Julia threads,
  `rwmh_compute!` shares one posterior workspace between threads (not fixed).

**MCMC convergence diagnostics (2026-12-22, `test/parity/mcmc_diagnostics`; the numbers are entries of pydynare's `DYNARE_BUGS.md`, each checked in MATLAB R2026a first).**

- **Convergence diagnostics figures under `nograph` (DYNARE_BUGS.md #1000).** MATLAB's
  `mcmc_diagnostics.m` draws and saves `<model>_udiag<k>` and `<model>_mdiag` whatever `nograph`
  (checked: the fixture run with `nograph` wrote the 13 `.eps` files). Dynare.jl does the same
  (follows MATLAB, as the brief asked). Decision possible for the user: pydynare suppresses them
  under `nograph`.
- **Raftery and Lewis on the last mh file only (#65).** MATLAB passes `x2`, the last file of each
  chain, to `raftery_lewis.m`. Dynare.jl gives MATLAB's result: rows from
  `(files - 1) * MAX_nruns + 1` with `MAX_nruns = ceil(MaxNumberOfBytes/(npar+2)/8)` at MATLAB's
  default `MaxNumberOfBytes` (1e8; Dynare.jl has no such option), i.e. the whole chain unless it
  has more than `MAX_nruns` draws (328948 for SW2007). Checked on a MATLAB chain split into three
  files (`sw_diag1`, exact).
- **Inefficiency factors: Parzen weights shifted by one lag (#66), `-Inf` with fewer than 4 kept
  draws (#72).** Both MATLAB's result in Dynare.jl (checked: 88 `mcmc_ifac` cases and a 3-draw case,
  within 3.7e-15 and exact).
- **`raftery_lewis.m` never returns when a thinned chain reaches one draw (#840).** pydynare reports
  the Octave variant (the first loop, via complex `log`). In MATLAB R2026a the first loop ends (the
  real part of the complex BIC is compared), but the `k_ind` loop then tests a one-draw chain whose
  BIC is `+Inf` forever: `raftery_lewis([1;0;0;1], 0.5, 0.1, 0.95)` was still running after 3
  minutes (checked 2026-12-22, then stopped). Dynare.jl raises an error there (tested); elsewhere it
  takes the real part as MATLAB does.
- **Manual and code: Geweke with several chains.** The manual says `geweke_interval` and
  `taper_steps` "require `mh_nblocks=1`"; `mcmc_diagnostics.m` computes Geweke's diagnostics for
  every chain whatever their number. Dynare.jl follows the code.
- **Manual and code: Geweke's posterior mean and standard deviation.** They are computed on the whole
  chain, burn-in included (the first `mh_drop` share is dropped only from the two compared samples).
  Dynare.jl follows the code.
- **Printing order.** MATLAB prints the diagnostics before the posterior statistics; Dynare.jl after
  the posterior analyses (the call sits after `estimation_mcmc!` to keep the shared hunk small). The
  numbers don't depend on the order (no random numbers).
- **`graph_format` of the estimation command** applies to the convergence diagnostics figures only;
  `plot_priors`, `mode_check` and the MCMC plots still save PNG whatever it says (they predate it;
  agent `pgraph` may wire it to its figures).
- **A parameter that never moves (Geweke).** `geweke_moments.m` computes the variance as
  `mean(x^2) - mean^2`, which rounding can make negative for a constant chain: MATLAB's standard
  deviation and NSE are then complex (checked in MATLAB R2026a on `0.1*ones(2100,1)`; rounding noise
  either way). Dynare.jl gives NaN there (and a NaN p-value where the test statistic is NaN).
- **Inefficiency factors not written to the mh history file.** MATLAB stores them in
  `record.InefficiencyFactorsPerBlock`; Dynare.jl's `MHRecord` has no such field, and they are in
  `results.estimation.convergence.inefficiency_factors`.
- **MATLAB's quantile in `raftery_lewis.m`.** On the reference machine MATLAB R2026a uses its own
  `quantile` (base MATLAB, `prctile`'s default method), not Dynare's `missing/stats/quantile.m`
  (R-8, used without the Statistics Toolbox); Dynare.jl reproduces MATLAB's (`which` recorded in the
  fixtures). A MATLAB without it would give other Raftery and Lewis values where the quantile falls
  on a draw.

**occbin_graph (2026-12-22, `test/parity/occbin_graph`).** Inputs where Dynare.jl differs from MATLAB 7.2, each checked in MATLAB (Mac mini, R2026a):
- Several shocks in the list (`occbin_graph y epss epsg;`): MATLAB fails with "Index in position 2
  is invalid. Array indices must be positive integers or logical values." (graph.m line 66,
  `exo_index = NaN(number_of_plots_to_draw_exo)` is an n × n matrix, so `shocks_sequence(:,
  exo_index)` meets NaN indices whenever n ≥ 2; not in pydynare's DYNARE_BUGS.md). Dynare.jl draws
  every shock, each panel equal to the panel MATLAB draws when the shock is alone (tested against
  the single-shock fixtures). Intended result.
- A list with shocks only (`occbin_graph epss;`): MATLAB draws the panel, then fails on its legend
  ("Unrecognized function or variable 'h2'": the linear line `h2` is only drawn for endogenous
  variables; with several figures it would pick up the previous figure's `h2`). Dynare.jl's legend
  names the piecewise path only. Intended result.
- A name that is neither an endogenous nor an exogenous variable (`occbin_graph y foo;`, or a
  parameter): both preprocessors accept it, and MATLAB drops it silently (varlist_indices.m with
  `nocheck`; it draws `y` alone, `fixtures_nkm_graph_unknown.csv`). Dynare.jl drops it too and
  draws the same figure, with a warning naming the symbols (lead's choice: the agent's first
  version raised an error, which stopped a `.mod` file that MATLAB runs). A name given twice is
  kept once with a warning, as MATLAB.
- A shock without surprise shocks (not in `exo_pos`): both raise "<shock> was not part of the
  shocks for OccBin.", but MATLAB's message takes the name from `var_list{i_var_exo(ii)}`, the
  list entry at the shock's index in `M_.exo_names` (pydynare DYNARE_BUGS.md OccBin #69): another
  name, or an index error, unless the positions happen to coincide (they do in the test's
  `occbin_graph y epsi;`, where MATLAB's message is right). Dynare.jl always names the shock.
Also as MATLAB (not a discrepancy): `nograph` does not stop occbin_graph's figures (#71); the
linear page of a shock panel holds zeros, not NaN (graph.m's second `end+1` comes after the first
assignment has grown the array), so a shock panel's axis limits include zero.
Sweep: `Guerrieri_Iacoviello_2015_rbc.mod` now runs to the end (two `occbin_graph` commands; not
compared with MATLAB); `Guerrieri_Iacoviello_2015_nk.mod` still stops, now at inline MATLAB code
before its first `occbin_graph` (it cuts `oo_.occbin.simul.piecewise` to periods 6 to 15). pydynare's
OccBin entries #69 and #71 were checked in MATLAB 7.2 (above). Not covered by a fixture: the axis
limits of a shock that is nonzero in every period. `TeX` output is not written, and a
`graph_format` or `nodisplay` set by an earlier command is not seen by the `.mod` command.

**Graphs of the estimation command (2026-12-22, `test/parity/posterior_graphs`; numbers are entries of pydynare's `DYNARE_BUGS.md`, each checked in MATLAB R2026a first).**

- Dynare.jl doesn't compute the kernel densities of the posterior IRFs, moments and smoothed objects
  (MATLAB's `density` fields, switched off by `no_posterior_kernel_density`).
- **Complex plug-in bandwidth** (DYNARE_BUGS.md #795, checked in MATLAB 2026-12-22): `mh_optimal_bandwidth`
  with `bandwidth = -1` gives a complex bandwidth when its estimate `Ihat2` is negative; MATLAB goes on and
  `kernel_density_estimate` keeps the real part of a complex convolution. On the 500 kept draws of
  `stderr ea` of the fixture the triweight kernel does it (MATLAB: 0.01138 + 0.00827i). Dynare.jl raises an
  error. Not reachable from the estimation command (the densities of the parameters use the rule-of-thumb
  bandwidth).
- **`bandwidth = -2`** (#790, 7.2): MATLAB fails ("'n' undefined"); Dynare.jl raises an error. **Kernel
  named in another case with `-1`** (#791): MATLAB fails on an undefined `k6`; Dynare.jl raises an error.
- **MATLAB's `pltorg` and Dynare.jl's** differ for fewer than 9 panels (MATLAB: 2 × 1, 3 × 1, 2 × 2,
  3 × 2 figures; Dynare.jl's `pltorg`: 3 × 3 with a smaller last layout). The ported graphs use
  `matlab_pltorg`; the older Dynare.jl graphs (IRFs, forecasts, mode_check) keep `pltorg`.
- **File names**: `<model>/graphs/<Name>_<k>.<ext>` (Dynare.jl's convention) where MATLAB writes
  `<model>/graphs/<model>_<Name><k>.<format>`; eps and fig are PNG files.
- **`mh_autocorrelation_function` with type `PosteriorDensity`**: MATLAB raises "Not enough input
  arguments" without a name and draws nothing with one; Dynare.jl does the same.
- MATLAB's `oo_.prior_density` exists only when the posterior densities are plotted (not with `nograph`);
  `posterior_density_results(context).prior_density` is `nothing` then.
- `graph_format` reaches every graph of the estimation command (Priors, `mode_check`'s `CheckPlots_<k>`,
  the convergence diagnostics, PriorsAndPosteriors, smoother graphs, trace plots, autocorrelations). The forecasts of the `forecast` option draw +forecasts/graph.m's figures in it too.
- `mh_conf_sig` enters the band of the posterior IRF graphs only: pm3.m draws the deciles and the mean, not
  the HPD interval.
- Smoother graphs on paths not compared with MATLAB (they run without error in the existing parity tests):
  OccBin PKF and IVF smoothers, `prefilter = 1` (the data mean added back to the raw data), `loglinear`,
  the diffuse smoother, missing observations (NaN in the raw data).
- Not checked: Julia 1.10 and x86_64; `graph_format = fig` (saved as PNG like eps); correlation parameters
  (`CC_` names) in the density figures and trace plots; generate_trace_plots with a MATLAB expression
  other than an integer, `[a b]`, `[a,b]` or `a:b`.

**Local patches of the Dynare 7.2 installs: the three fixes in Dynare.jl (2026-12-22, `test/parity/local_fixes`).**

**OccBin PKF likelihood above 1e7 (local patch of `dsge_likelihood.m`; 2026-12-22).** Stock Dynare 7.2
returns, with the OccBin likelihood, values of any size with `info = 0`; under the piecewise Kalman
filter, failed regime searches can give finite values up to 1e24 in size (the patch's comment;
our searches on NKM found none: `scan_stock.m`, 177 wide draws, and the 200 prior draws of
`occbin_nkm/pkf_branch_scan.csv`), and tiny shock standard deviations give genuinely large values
(NKM with one shock standard deviation times 0.001: 6.2e7 to 1.1e8). The user's local patch rejects
`abs(likelihood) > 1e7` (`fval = Inf`, `info(1) = 50`, `info(4) = 0.1`, `exit_flag = 0`): the
optimisers then use the penalty `base + 0.1` (`penalty_objective_function.m`), `mode_check` a NaN,
the MCMC a rejected proposal, `hessian.m` `Inf`, and `initial_estimation_checks` stops with the
singular-forecast-error-variance error. Dynare.jl does the same by default (`occbin_likelihood_trapped`,
in `occbin_pkf_loglikelihood` and, with code 50, in `newrat_objective`); the threshold is a
constant (`OCCBIN_LIKELIHOOD_TRAP_THRESHOLD = 1e7`). Stock 7.2's behaviour: `options_.occbin.likelihood.trap = false;`
in the `.mod` file (a native statement; MATLAB would store and ignore the field) or
`set_occbin_likelihood_trap!(context, false)`; the setting persists through `occbin_setup` and
`estimation` (`context.work.occbin.likelihood_trap`). Not concerned: the inversion filter (MATLAB's
objective is then `occbin.IVF_posterior`, which has no such test; the hard-coded `dsge_likelihood`
calls that remain with the IVF, in `draw_init_state_from_smoother.m` and `identification`, are not
ported), and the linear likelihood. Parity (`test/parity/local_fixes`): at the three points, MATLAB
with the patch `(Inf, 50, 0.1)`, equal in Dynare.jl. With the switch off Dynare.jl gives, as stock MATLAB, code 0 and a finite value above 1e7. At
the three points the value differs from stock MATLAB's by more than 1e-9 relative (8e-3 at
`sigz_x0.001`, 9.4e-9 at `sigs_x0.001`, 7.0e-6 at `sigi_x0.001`): settled on 2026-12-23 as
ill-conditioned points where stock MATLAB's own value moves, compared with the measured-noise
criterion (`|Julia - MATLAB| <= 10 move + 1e-9 max(1, |MATLAB|)`, `test/parity/measured_noise.jl`),
which they pass. Evidence (`test/parity/local_fixes`, README): stock MATLAB's per-period trace
(`trace_stock_points.m`, `stock_trace.csv`) has the same regimes as Dynare.jl in all 120 periods at
the three points; the filtered state `a0` leaves rounding first (1e-11 to 1e-10 at period 2) and
the per-period likelihood follows (first period outside 1e-9 relative: 4 at `sigz` and `sigs`, 2
at `sigi`; `P1` stays within 2e-13 except at `sigz`, 6.9e-9); with one shock standard deviation 1000 times
smaller, cond(F_t) reaches 4.8e8 (`sigz`), 3.8e5 (`sigs`), 2.3e7 (`sigi`), against at most 290 at
the mode-file point. Stock MATLAB's own move under the 1e-13 perturbations of the protocol
(`make_trap_noise.m`, `trap_noise.csv`, M4, stock files): 1.08e6, 0.90 and 737 (bounds 1.08e7, 9.1,
7.4e3; at `sigz_x0.001` the bound is 0.17 of the value, so the check asserts little there);
Dynare.jl's own objective moves by 1.2e6, 0.59 and 825 under the same perturbations
(`diagnose_stock_points.jl`, not a test), so there is no offset hidden by the scatter. At `sigz_x0.001` even the regime history moves
under these perturbations (Dynare.jl: 12, 0, 3, 3 of 120 periods change), so the regimes are
compared with `stock_trace.csv` period by period only at the mode-file point, `sigs_x0.001` and
`sigi_x0.001`. At the mode-file point both agree within 1e-9 relative (MATLAB's move there 7.6e-9,
not listed).

**The OccBin PKF likelihood loses digits in the tails of wide priors, in MATLAB and in Dynare.jl alike (2026-12-29;
agent's diagnosis on the Mac Pro, `test/parity/occbin_pkf_tails`).** Rounding in both programs, no fault of the port, no
source file changed. NKM, observations 36 to 51 (the estimation sample of the sampler cases of `smc_samplers`), 187
points: 100 prior draws and the 87 different particles of the sampler's runs with wide priors. 7 are infinite on both
sides; at the 180 finite ones the regimes of all 16 periods are the same, in the base run and in MATLAB's 4 runs with
the parameters nudged by 1e-13. Gap / |objective|: median 7e-14, 90 % 5e-11, 95 % 7e-10, maximum 5.5e-7; seven exceed
the plain tolerance, at most 1.2 times MATLAB's own move, and 10 times that move covers the gap at all 180.

Cause: the variance update `P - K*P` and the updated state rebuilt from the smoothed state of the period before (`a1 +
P1*r`, `+occbin/kalman_update_algo_1.m`, repeated by the port), with long binding regimes (periods 7 to 9: norm of `T`
up to 130) and `cond(F)` up to 7e5. A filter in 256-bit arithmetic gives the same likelihood with MATLAB's matrices and
with Dynare.jl's (to 1e-11), and both programs are off it by the same order (draw 56: +3.1e-5 and -5.3e-5; draw 178:
-3.3e-6 and +1.6e-6), while the exact likelihood moves by only 1e-9 to 3e-9 under the nudge. With both formulas replaced
on both sides by ones equal in exact arithmetic the gap drops from 8.3e-5 to 5.7e-9 (draw 56) and from 4.9e-6 to 4.0e-9
(draw 178); either alone does not do it. Prior draws 7, 37 and 47 of `occbin_nkm` (120 observations) have the same
cause.

The inversion filter, which has no covariance recursion, is not affected: at the same points 5 infinite on both sides,
182 finite, median gap 2e-14 relative, maximum 5.4e-10, none above the plain tolerance. The test lists the setting as a
whole (wide priors, this sample, both filters), by cause; `measured_noise_check` keeps the plain tolerance wherever 10
moves don't exceed it (worst gap over bound: 0.12 with the PKF, 0.01 with the inversion filter). By the agent's runs on
the Mac Pro (Julia 1.13.2): 10 of 10 with each preprocessor, with and without `--check-bounds=yes`; `occbin_nkm`,
`occbin_filter_options`, `occbin_pkf_me`, `occbin_pkf_missing`, `occbin_filter_estimation` and `check_bits.jl` not rerun
(no file of `src/` changed). Not checked: arm64 and Julia 1.10; the full sample only at draws 1, 2, 7, 37 and 47 of the
existing scan, with MATLAB's values from the M4; in the 256-bit filter the matrices of the regimes and the initial
variance are the Float64 ones of each side (the initial variance is Dynare.jl's in both; it agrees with MATLAB's to
4e-13).

**OccBin solver error code inside the PKF (local patch of `+occbin/solver.m`; 2026-12-22).** Stock
Dynare 7.2's `occbin.solver` returns resol's info vector (`[19 NaN]`, `[24 NaN]`, `[22 NaN]`...),
which reaches `if info` in `kalman_update_engine.m` and raises "NaN values cannot be converted to
logicals"; with the patch it returns the first element and the failed update ends in an infinite
likelihood (dsge_likelihood info 320). Dynare.jl's codes are integers and its PKF builds the regime
solution once per parameter vector, so it behaves as the patch (tested: the update engine with
failing updates returns the code and Inf after its fallbacks). MATLAB evidence at function level
only (`occbin.solver` with `gbar = NaN`: `[24 NaN]` and the error in stock, `24` with the patch,
`fixtures_solver_flag.csv`): no NKM point reaches it inside the filter (the filter's `resol` runs
with the parameters and starting point that `dsge_likelihood` has already solved, and NKM's
analytic steady state never flags an error), so it was not compared at the objective level.

**`mh_recover` after a `load_mh_file` continuation, and with chains completed after the first
incomplete one (local patch of `posterior_sampler_core.m`; 2026-12-22).** Stock Dynare 7.2's
`mh_recover` (i) overshoots the draw index by the draws of the previous sessions when the
interrupted run was a `load_mh_file` continuation (the loop never runs, out-of-bounds index), and
(ii) errors with unassigned outputs for chains that completed the interrupted run but come after
the first incomplete chain. Dynare.jl's `mh_recover` works on its own files (MATLAB runs can't be
recovered by it) and handles both: the recovered draws equal the uninterrupted run's
(`test_mcmc_options.jl`). Not compared with MATLAB (no interrupted MATLAB run).

**Posterior IRF, posterior smoother, forecast and calib_smoother graphs (2026-12-22, `test/parity/posterior_graphs2`;
each checked in MATLAB R2026a on the fixtures).**

- **File names and folders**: MATLAB saves the posterior IRFs in `<model>/Output/<model>_Bayesian_IRF_<shock>_<k>`,
  pm3's figures in `<model>/graphs/<model>_<name3>_<variable>` (the last variable of the figure, which need not have a
  panel: `Trend_lab` holds the observed variables only), the forecasts in `<model>/graphs/forcst<k>` and
  `forcst_ME<k>` without the model's name. Dynare.jl: everything in `<model>/graphs`, `Bayesian_IRF_<shock>_<k>`,
  `<name3>_<variable>`, `forcst_<k>`, `forcst_ME_<k>` (eps and fig as PNG).
- **pm3's figure names** are "<tit1> 1" for the first figure and "<name3> <k>" for the others ("Smoothed variables 1",
  "SmoothedVariables 2"); kept. pm3_core.m saves a figure at the last variable even when it is empty (the last
  variable's mean all NaN right after a full figure): kept, not reached by the fixtures.
- **pm3 also draws the smoothed constant and trend** (`Constant`, `Trend`), which the earlier port didn't store: the
  posterior smoother now stores `oo_.Constant` (steady state per draw) and `oo_.Trend` (zero for observed variables,
  NaN otherwise; no observation trends or `prefilter` after an MCMC in Dynare.jl).
- **PosteriorIRF_core2.m loops over every shock**: those outside `irf_shocks` have zero mean responses and zero HPD
  bounds, which the default threshold leaves out; with `irf_plot_threshold <= 0` MATLAB draws them (zero lines, zero
  bands). Dynare.jl does the same (not compared: no fixture with a threshold of 0).
- **MATLAB's `axis tight`** on the IRF panels leaves `YLimMode` automatic (R2026a: `YLimitMethod` tight); the tight
  limits (including the areas' base value) are compared as values.
- **`options_.nograph`, `nodisplay`, `graph_format`, `plot_priors` persist in MATLAB from command to command**
  (verified for `nograph`: `stoch_simul(nograph)` then `calib_smoother`, `forecast` or `estimation` draws nothing,
  `pg2_cs_ng`, `pg2_fc_ng`, `pg2_v_ss_nograph`). Dynare.jl keeps them in `persistent_graph_options` (set by
  `stoch_simul`, `estimation`, `forecast`): `calib_smoother` and `forecast` read all four, `estimation` reads `nograph`
  and `nodisplay` (not an earlier `graph_format` or `plot_priors = 0`: its own defaults), `stoch_simul`'s own graphs
  read none (still its own options only). An `estimation` with the default `graph_format = eps` doesn't reset a format
  an earlier command set (Dynare.jl can't tell the default from an explicit `eps`). Only `nograph` persistence is
  compared with MATLAB; `nodisplay`, `graph_format` and `plot_priors` persistence are untested.
- **`calib_smoother` draws the prior densities** (dynare_estimation_init.m) when the model has an `estimated_params`
  block with priors; Dynare.jl does too. The shock decompositions reach evaluate_smoother.m too, but MATLAB sets
  `nograph` and `plot_priors = 0` before (shock_decomposition.m lines 113-114, realtime_shock_decomposition.m 109-110,
  initial_condition_decomposition.m 99-100; checked 2026-12-23 on SW2007, `test/parity/shock_decomposition_graphs`):
  no prior or smoother graph there, in MATLAB and in Dynare.jl. (The earlier note that MATLAB draws them there was
  wrong.) `plot_shock_decomposition`'s own charts: the new fixtures record MATLAB's chart files and figure structure
  but they are not compared (the command stays partial).
- **OccBin smoother's own plots** (2026-12-23, `test/parity/occbin_smoother_plots`): ported (the one figure MATLAB 7.2
  draws there, "OccBin smoothed shocks"; `+occbin/plot_regimes.m` is called by no 7.2 code, and DSGE_smoother.m draws no
  figure of smoothed variables and nothing during its iterations). Differences and notes:
  - `smoother_debug`: MATLAB also saves `Occbin_smoother_debug_regime_history.mat` (the regime history of each
    iteration) in the current folder; Dynare.jl doesn't write it (`@test_broken` in `osp_cs_debug`; the same history
    is in `results.occbin.smoother.regime_history_iter`).
  - With `TeX`, MATLAB writes `<model>/latex/<model>_OccBin_smoother_plots.tex` (only under eps) and LaTeX titles;
    Dynare.jl's estimation rejects `TeX` (unchanged), calib_smoother has no TeX option.
  - MATLAB's text box "Linear" is written on the last figure even without the linear smoother (DSGE_smoother.m line
    664 lacks the test of lines 644-646): Dynare.jl does the same; only reachable with
    `options_.occbin.smoother.linear_smoother = false`, which Dynare.jl doesn't support. Read from the code, not run.
  - `options_.occbin.smoother.plot = false;` keeps its value through later `occbin_setup` commands (setup.m doesn't
    call set_default_options; read from the code, tested only with the line after `occbin_setup`). Before the
    `occbin_constraints` block MATLAB's set_default_options would reset it: not checked; in Dynare.jl the value stays.
  - The realtime decomposition with OccBin draws, as MATLAB, one set of figures per vintage (119 for 120
    observations), all saved over the same file (slow: a Plots.jl figure per vintage; 523 s in MATLAB).
  - **Side effect:** every OccBin smoother run of calib_smoother, the decompositions, the keyword `calibsmoother!` and
    the estimation's classical smoother now draws and saves a PNG with Plots.jl, also under `nograph` (as MATLAB).
    That adds Plots.jl's time to first plot to these commands: for benchmarks of the OccBin smoother switch the plots
    off with `options_.occbin.smoother.plot = false;`.
  - When the realtime pass fails, MATLAB leaves its waitbar windows ("OccBin: Piecewise Kalman Filter.") open;
    Dynare.jl has no waitbar.
  - Drawn with Plots.jl: the text boxes go into the figure's title ("OccBin smoothed shocks (Linear, Piecewise)");
    the stored `GraphFigure.name` is MATLAB's. The solid line's colour is MATLAB R2026a's default first colour.
  - Not compared with MATLAB: more than nine shocks (several figures), a shock below 1e-8 (skipped; NKM has three
    nonzero shocks), the periodic branch (warning 321), `smoother_debug` on a run that does not converge.
  - pydynare DYNARE_BUGS.md #71 (OccBin figures ignore `nograph`): checked in MATLAB (`osp_cs_ng`, `osp_est_mf`):
    true for the smoother's plots too; Dynare.jl follows MATLAB. #1015 (the TeX loader of DSGE_smoother.m lacks its
    closing line): TeX is not supported, not reachable.
- Not checked in MATLAB: a forecast horizon of 1 (MATLAB's `xlim([1 1])` in +forecasts/graph.m and pm3_core.m would
  fail); Dynare.jl draws without limits there.

pydynare's DYNARE_BUGS.md: entries #1000 to #1018 concern other figures (convergence diagnostics, DIME, online filter,
mode_check 6.5, BVAR, MS-SBVAR, sensitivity analysis, TeX loaders, Octave); none concerns PosteriorIRF_core2.m,
pm3_core.m, +forecasts/graph.m or plot_classical_smoother_results.m. Other entries read: #71 (OccBin's figures ignore
`nograph`, the OccBin smoother's plots included: those plots are not ported, so Dynare.jl draws none, with or without
`nograph`; recorded above), #64 (`oo_.FilteredVariablesKStepAheadVariances` holds the means: not a graph, unchanged), #59
(recursive estimation's forecast plots under `nograph`: recursive estimation raised an error in Dynare.jl then; since 2026-12-28, E12, `nograph` turns these plots off), #983 (the
smoother's undefined output when the model doesn't solve: not a graph), #1020 (get_smooth/get_update after a posterior
run: accessors), #368 and #960 (forecast numbers). None applies to the ported graphs, so none was checked in MATLAB for
this work.
- **Rank condition (MATLAB's error 5)**, fixed 2026-12-30 (`test/parity/rank_condition`; found by the session that ported
  `sensitivity`, diagnosed and fixed by an agent, inspected by the lead): the solver tested the number of explosive roots only.
  `compute_first_order_solution!` now tests `rcond(Z22) < 1e-9` (`check_rank_condition`, `src/perturbations.jl`;
  `RankConditionException` with MATLAB's message; matlab/stochastic_solver/dyn_first_order_solver.m), so `stoch_simul`, the
  objectives, `osr` and the moments give code 5. **Behaviour that changed:** at such points the solution was NaN or huge, the
  objectives gave 50, 304, 320 or 45, and where `Z22` is nearly but not exactly singular the inversion filter and the linear filter
  could return a finite likelihood (the agent's runs: 16 of 23 points on an NKM changed to have such points, where MATLAB gives code 5
  and `Inf`; none of 5000 prior draws of the NKM or of Smets and Wouters with their own priors fails the condition).
  `blanchard_kahn_rcond` and `check` read LU factors as Schur vectors (`gs_solver!` factorizes `Z22'` in place) and could pass a
  failing point (1.3e-3 where MATLAB has 2.3e-14): fixed (`schur_rcond`). The lead's runs on the Mac mini (Julia 1.13.6): the new
  test 1357 checks, without and with bounds checking and with the 7.2 build; `benchmark/occbin_nkm/check_bits.jl` (7929 lines) and
  `benchmark/estimation_speed/check_bits_search.jl` (11498 lines) identical to `main`; `stoch_simul`, the OccBin likelihoods and
  solver, Smets and Wouters, `qz_criterium`, `initial_estimation_checks`, `osr`, newrat, identification, the DSGE_mod sweep, the MCMC
  and the sensitivity tests unchanged. One evaluation of the NKM objective, the agent's three interleaved rounds before and after:
  no difference beyond the spread (PKF 1.085 to 1.098 and 1.081 to 1.116 ms, inversion filter 0.584 to 0.594 and 0.582 to 0.594 ms).
  Remaining differences: with `order >= 3` or `k_order_solver` MATLAB's message is "k_order_pert was unable to compute the
  solution"; the penalty of code 5 agrees to about 0.4 of 31 (the 1-norm depends on the basis of the decomposition) and is not
  compared. **Open:** `src/global/block_firstorder.jl` and `src/perfectforesight/gmres_solver.jl` call the solver directly and don't
  test the rank; `rank_condition_fails` of `src/gsa/stability.jl` is now redundant. Not run at such points: an MCMC, `dsge_var`,
  the nonlinear filters, `calib_smoother`.

## Options: pinned build, 7.2 binary, Dynare.jl (2026-12-22)

Probed 2026-12-22 on small `.mod` files (fs2000 of `estimation_options2`, NKM of `occbin_nkm`, a
6-variable RBC model) with both binaries; "Dynare.jl" is what `dynare()` does with the 7.2 binary
(a probe script of the agent, not kept in the repository).

| Command / option | Pinned build (jll 7.0.0) | 7.2 binary (JSON key) | Dynare.jl with the 7.2 binary | Test |
|---|---|---|---|---|
| `shocks`: `skew e = v` | syntax error | `skewness` list (also empty in every `shocks` statement) | v ≠ 0: error "shocks: skew is not supported by Dynare.jl"; v = 0: accepted (MATLAB drops zero rows of `M_.Skew_e`) | `test_preprocessor.jl` (handler and, with 7.2, the `.mod`) |
| `skew` lines in `estimated_params`, `estimated_params_init`, `estimated_params_bounds`, `estimated_params_remove` | syntax error | `{"var": <shock>, "type": "skewness", ...}` (bounds: also the #863 unquoted expression) | error "<block>: skew e is not supported by Dynare.jl" (before this change such an entry would have been read as the standard deviation of the shock) | `test_preprocessor.jl` (the four handlers; with 7.2 the `.mod`) |
| `perfect_foresight_setup(endval_steady_nocheck)` | syntax error | `simul.endval_steady_nocheck` | supported | `perfect_foresight` s07, e07: real checks with 7.2 |
| `perfect_foresight_solver(allow_nonfinite_values)` | syntax error | `simul.allow_nonfinite_values` | supported | o31: real checks with 7.2 |
| `preconditioner`, `block_diagonal_lu_maxlu`, `_nlu`, `_nperiods`, `_relu` | syntax error | `simul.preconditioner`, `simul.block_diagonal_lu_*` | error (stack_solve_algo 2 and 3 are not supported) | o40, o41, o41b, o42, o43, o44: the error with 7.2 |
| `extended_path`: `integration`, `tree`, `number_of_quadrature_nodes`, `hybrid = N` | syntax error | `ep.stochastic.IntegrationAlgorithm`, `ep.stochastic.algo`, `ep.stochastic.quadrature.nodes`, `ep.stochastic.hybrid_order` | supported: the `.mod` file runs and the options Dynare.jl reads equal the recorded 7.2 options; the paths are compared through `extended_path_simulation!` with MATLAB's replayed shocks, as for every x case | phase 4 x cases with 7.2 |
| `estimation(frequentist_smoother = false)` | syntax error | `frequentist_smoother` | supported (no classical smoother) | `estimation_options3`: from the `.mod` with 7.2 (no MATLAB fixture, as before) |
| `mode_check_neighbourhood_size = Inf` | invalid JSON (bare `Inf`) | same bytes | repaired to `Inf`: supported | `estimation_options2` `fs_mc_inf`: MATLAB fixtures, both binaries |
| `mode_check_neighbourhood_size = -Inf` | invalid JSON | same | repaired to `-Inf`; Dynare.jl's error "must be positive" | probe only |
| `dsge_var = inf` | invalid JSON | same | repaired to `Inf`; runs (`rabanal_infinite` of `test/parity/dsge_var`) | `test_preprocessor.jl` (reader), `test/parity/dsge_var` |
| numbers as typed (`mh_jscale = .3`, `1.`, `01`) | invalid JSON | same | repaired to the numbers: supported | `test_preprocessor.jl` |
| `estimated_params_bounds` bound that is an expression (`corr e, u, -0.5, 0.5`) | invalid JSON (`(-0.5)` unquoted) | same | repaired to the expression's string, evaluated: bound -0.5 as MATLAB's `estim_params_.corrx(tmp1,4) = (-0.5)` | `test_preprocessor.jl` (bounds; no likelihood fixture with a `corr` bound) |
| `colormap = jet` (decompositions) | invalid JSON | same | repaired to `"jet"`; error "option colormap is not supported yet" | `test_preprocessor.jl` (reader) |
| `shock_decomposition(kalman_algo = k)` | syntax error | `kalman_algo` | runs: the smoother option of `calib_smoother` (0 to 4); not compared with MATLAB in this command | probe only |
| `shock_decomposition(kalman_tol)` | syntax error | `kalman_tol` | error "option kalman_tol is not supported yet" | probe only |
| `shock_decomposition(use_univariate_filters_if_singularity_is_detected)` | syntax error | same key | error (the message named the `calib_smoother` option before; fixed to the option used) | probe only |
| `shock_decomposition(forecast_type = ...)` | syntax error | `shock_decomp.forecast_type` | error "forecast_type is not supported yet" | probe only |
| `calib_smoother(use_univariate_smoother_if_singularity_is_detected)` | syntax error | same key | error "not supported yet" | probe only |
| `use_shock_groups = default`, `realtime_shock_decomposition(kalman_algo)`, `graph_format = png/svg`, `forecast_type` in `estimation` | syntax error | **also rejected by 7.2**: not a gap of the pinned build | — | — |
| `with_epilogue`, `epilogue` block | accepted, no epilogue in the JSON | same (7.2 accepts the block, writes nothing for it) | error "with_epilogue is not supported yet" | `shock_decomposition` `fs_sd_epilogue` (`@test_broken`, unchanged) |
| `stoch_simul(dr = aim)` | syntax error | `aim_solver: true` | error "dr = aim is not available in Dynare.jl" | `stoch_simul` with 7.2 |
| `occbin_setup`: `smoother_first_period_occbin_update`, `smoother_max_number_of_iterations`, `smoother_plot` | syntax error | `smoother.*` | error (MATLAB 7.2 ignores them: `occbin.setup` doesn't copy them) | `test_occbin_smoother.jl` (handler) |
| `occbin_setup`: `filter_init_periods_using_particles`, `filter_particle_*`, `simul_periodic_solution_strict`, `simul_periodic_solution_threshold`, `simul_reset_regime_in_new_period`, `posterior_importance_sampling*` | syntax error | `filter.*`, `simul.*`, `posterior_importance_sampling.*` | error "occbin_setup: option ... is not supported yet" | probe only |
| `estimation`: `estimate_initial_states_endogenous_prior`, `use_pct`, `skewed_kalman_*` | syntax error | same names / `parallel_info.use_pct.*`, `skewed_kalman.*` | error "estimation: option ... is not supported yet" | probe only |
| `heteroskedastic_shocks` block | accepted; rejects dates in `periods` and the option `heteroskedastic_filter` of `shock_decomposition` | accepted | ported 2026-12-28 (`test/parity/heteroskedastic`) | run |
| `shock_paths` block | the lines of the block are passed on as `native` statements; one that begins with `var x;` stops it ("Symbol x declared twice with different types!") | invalid JSON (#409: `"period2" :2"`, repaired); the leads and lags of `prev.x(...)` and `learnt_in(...).x(...)` are missing in it (read from a second run in MATLAB mode) | ported 2026-12-28 with the 7.2 binary; with the pinned one an error that names the block and `DYNARE_PREPROCESSOR` (in both cases) | `parity/shock_paths`, `test_preprocessor.jl` |
| `stoch_simul(nonstationary)` (Julia-only) | supported | syntax error | preprocessing error with the preprocessor's message and the binary | `trend_models` `*_jl_orig`: `@test_broken` with 7.2 |
| `initval` after `endval` (Julia-only) | accepted | "an 'initval' block cannot appear after an 'endval' block" | preprocessing error | `test_preprocessor.jl`; `example1pf_endval` in `runtests.jl` |
| undefined symbol in `steady_state_model` (Julia-only) | accepted | error ("variable 'psi' is undefined in the declaration of variable 'y'") | preprocessing error | `test/models/example5` (no test runs it) |
| `perfect_foresight_solver` without `perfect_foresight_setup` | accepted | error (as MATLAB) | preprocessing error | s17 (MATLAB's error: passes with both) |
| `set_dynare_seed`, `initval_file` and its options | accepted | accepted, same JSON | unchanged | — |

## pydynare's list of Dynare bugs against Dynare.jl (2026-12-21)

`PYDYNARE_TRIAGE.md` is a triage, by reading code only (nothing was run), of the entries of
pydynare's `DYNARE_BUGS.md` (CLAUDE.md section 2) in the areas Dynare.jl has ported: 180 entries,
of which 108 can't be reached in Dynare.jl, 30 where Dynare.jl does what was intended, 20 where it
raises an error, 14 where it gives MATLAB's (buggy) result, 6 unknown. It is an agent's reading,
checked by the lead only where a line below says so. No OccBin entry makes a successful OccBin
estimation give another number than MATLAB's. To act on, in the triage's order (status in
brackets; update as they are done):

1. #34 `weibull_pdf` priors: `weibull_specification` solves an equation without a root (sign
   error, read and confirmed by the lead; upstream code); every Weibull prior failed. [done
   2026-12-21: ported from `weibull_specification.m`; `p3` shifts the prior, `p4` is ignored as
   in MATLAB; `test/parity/priors_shocks`]
2. #985 calibrated covariance or `corr` of shocks with an estimated `stderr`: Dynare.jl keeps the
   covariance of the `shocks` block; MATLAB keeps the correlation (and zeroes a calibrated
   covariance, its bug). [done 2026-12-21: `Sigma_e` and `H` rebuilt in
   `set_estimated_parameters!` as `set_all_parameters.m` does, MATLAB's zeroing replicated;
   `test/parity/priors_shocks`, SW2007 variants and NKM with the PKF]
3. #960 `stoch_simul` drops to order 1 when the Hessian is zero at the steady state; MATLAB only
   when it is structurally zero. [done 2026-12-22: the fallback follows MATLAB's
   `M_.hessian_eq_zero` (no second-derivative entries in the preprocessor's output); MATLAB's
   error for purely backward models at order 2 and above; `forecast` after the fallback stops,
   as MATLAB does; `test/parity/stoch_simul` (cubic, linear, fallback/)]
4. #863 `estimated_params_bounds` with expression bounds: invalid JSON from the preprocessor. [open]
5. #418 `corr` of measurement errors with an unobserved variable: needs a clear error. [done
   2026-12-21: MATLAB's "has to be declared as observable" message]
6. #230 lmmcp: `error` counts residuals at the bounds; `success` ignores the solver's status.
   [done 2026-12-21: masked error and PATH's status; l01 tested. Superseded 2026-12-27: MATLAB's LMMCP solver is ported and
   its second, wrongly indexed masking reproduced (stock 7.2 is the target), see "ramsey_constraints" under Known discrepancies]
7. #977 a failed start of csminwel/newrat is reported as the posterior mode. [done 2026-12-22;
   the triage's reading of MATLAB was wrong: MATLAB stops before any optimizer, for every
   `mode_compute`, in `check_prior_bounds.m` or `initial_estimation_checks.m`; Dynare.jl now
   makes the same three checks with MATLAB's messages; `test/parity/estimation_side_effects`,
   SW2007 and NKM]
8. #21b newrat with the inversion filter: the diagonal-Hessian fallback has no Hessian (both
   sides fail there). [done 2026-12-22: MATLAB fails only when the first iteration improves by
   less than `ftol` (reproduced from a restart point: `MATLAB:innerdim` after 244 evaluations);
   Dynare.jl stops at the same evaluation with a clear error; replays in `test/parity/newrat`]
9. #82 `conditional_forecast(parameter_set=...)` leaves its parameters in the context. [done
   2026-12-22: confirmed (IRFs of a following `stoch_simul` off by up to 1.0); parameters,
   covariances and the first-order solution are restored; the other `parameter_set` commands
   already matched, except `calib_smoother` then `forecast` (Known discrepancies)]
10. #266 `smoother2histval` after an MCMC on a model with auxiliary variables. [done 2026-12-22:
    MATLAB's variable list (no auxiliary variables) and warning; `test/parity/small_commands` s2h_*]
11. #965/#967 `lin_solve.m`'s defaults missing in `sim1!` (may explain t_s04 and t_g01). [done
    2026-12-21: confirmed as the cause; both cases are now tested]
12. #180/#976 cycle reduction: default tolerance 1e-8 against MATLAB's 1e-7, no residual check.
    [done 2026-12-21: the MEX's behaviour measured; 401/403 reproduced on 36 points]
13. #341 `initval_file` is legacy code, not a port. [done 2026-12-21: ported, 22 cases]
14. to 17. smaller items (prior mode of a uniform prior [measured 2026-12-21, not changed: see
    Known discrepancies], `conditional_forecast(replic=1)`, a
    singular Jacobian with `solve_algo` 2/4, preprocessor edge cases): see the file.

The file also lists the case families of pydynare's OccBin and estimation case lists that
exercise ported options and have no parity test here (OccBin smoother with missing observations
and with measurement errors, regime loops 310/313 in the solver and the filter, constraints
written as expressions, the IVF at failure points, prior and MCMC edge cases, the diffuse filter
with unobserved unit roots).

## Decisions pending (for the user)

- **Nearer to MATLAB or nearer to the exact solution, where the two part** (2026-12-29; Garcia-Cicco et al. (2010) at order 3 under
  Julia 1.13 on arm64, "Decision-rule sweep" above): scale the QZ pencil of `korder_first_order` (the exact rule to 1e-11 on every
  set-up, 1.4e-9 from MATLAB's), or a correctly rounded power in `get_power_deriv` (MATLAB's outcome while the last bits fall on its
  side), or leave both and keep the mark. The lead's recommendation: leave the solver as it is (the port's target is MATLAB's result),
  try the correctly rounded power on the whole suite with its speed measured, and decide on that evidence. Julia's change of rounding
  of `^` with integer exponents on arm64 (1.13) could be reported to the Julia project: the user's call.
- **Draft bug reports for the Dynare Team** (2026-12-25, the user's request; `upstream-reports/dynare-7.2/`, the user posts
  them, nothing was sent): (1) `missing_DiffuseKalmanSmootherH3_Z.m`, `N_1` not updated where `Finf = 0`; (2)
  `missing_DiffuseKalmanSmootherH1_Z.m`, four errors in the diffuse periods with `Finf = 0` or without observations; (3)
  `prior_posterior_statistics_core.m`, forecasts per posterior draw with OccBin; (4) the macOS arm64 package's
  `kalman_steady_state` mex file (`_sb02od_` missing). Each has a small self-contained `.mod` that shows the fault on stock
  7.2, its output, the lines concerned and, for 1 to 3, a patch with the output after it. The lead reran the four reproducers
  and the three patched runs on the M4 (stock files): every line quoted in the drafts was reproduced. Not checked by the lead:
  the status in Dynare's `master` and the tracker items named in the notes (read by the agent at commit `9da5031c`).
- **A new named correction of Dynare 7.2: #101 (`sylvester3.m`)** (2026-12-29; E11b). The fixtures of the GMM derivatives for
  `nkm_order2`, and at order 3 (with the corrections of I4), come from MATLAB with named corrections; `i == n` for `i == 1` in
  `sylvester3.m` changes a derivative of the NKM's moments of order 2 by 3.5e-7 of its scale on the Mac Pro. To be decided with
  the corrections of I1, I3 and I4.
- **DIME's Jacobian: decided** (the user's decision of 2026-12-30, "We should add the term"). Dynare.jl's `dime_mcmc` includes the
  Jacobian of its transformation and so differs from Dynare 7.2's, which doesn't sample the posterior (E4, the samplers). The lead
  checked the derivation, reran the test on the Mac Pro (601 checks without and with bounds checking and with the 7.2 build) and
  the MATLAB script into an empty folder (every text fixture reproduced exactly). A reproducer and a patch of `dime.m` for an
  upstream report exist (the agent's; not yet in `upstream-reports/`).
- **Upstream's SMC experiment: removed** (the user's decision of 2026-12-30). `src/estimation/smc.jl`, `src/estimation/smc.m`,
  `test/test_smc.jl` and the function `smc_compute!` of `estimation.jl` are gone (its helper `prior_draw!` stays: `test/parity/prior_bounds` draws with it): not Dynare's
  algorithm, not reachable from a `.mod` file, and the test was not in `runtests.jl`. Dynare's own SMC samplers are `hssmc` and
  `dsmh` (E4). `ProximalOperators` was used by that file only and is now an unused dependency of `Project.toml`: taking it out
  changes the dependencies and the Manifests, so it waits for the user's yes.
- **More accurate than MATLAB in the piecewise Kalman filter, or its bits** (2026-12-29; "The OccBin PKF likelihood loses digits
  in the tails of wide priors"): replacing the two update formulas (Joseph's form and the filter's own state) would bring
  Dynare.jl within about 1.4e-8 of the exact value at the five draws of the diagnosis. It would change the bits of every PKF value
  and leave the gap to MATLAB as large as MATLAB's own error; its effect on speed and on the other PKF tests is not measured. Not
  done.
**Local patches in the Dynare 7.2 installs (found 2026-12-22; decided by the user the same day).** Since
2026-12-22 the Dynare 7.2 installs of both machines carry three local patches, made outside this
project (Mac mini 14:18, Mac Pro 16:53), each with the stock file kept beside it as
`<name>.orig-72`:
- `matlab/+occbin/solver.m`: returns `error_flag(1)` instead of the vector `error_flag`
  (stock 7.2 can pass `[19 NaN]` on to `if info` in `kalman_update_engine.m`, which then raises
  "NaN values cannot be converted to logicals").
- `matlab/estimation/dsge_likelihood.m`: with the OccBin likelihood, a value with
  `abs(likelihood) > 1e7` becomes a rejection (`fval = Inf`, `info(1) = 50`). Stock 7.2 returns
  such values with `info = 0`.
- `matlab/estimation/posterior_sampler_core.m`: two fixes of `mh_recover` (the draw index when
  the interrupted run continued an earlier one; chains that had finished before the crash).

What it means here. Every fixture committed up to `90c73bc` comes from stock code: all were
written before the patch times except `test/parity/estimation_options2/fixtures_mode_check_noise.csv`
(Mac mini, 15:54), which is fs2000 without OccBin and without an MCMC and so reaches none of the
patched lines. From now on a fixture script that reaches these lines gives the patched result:
that is the case of any OccBin estimation or scan with the PKF whose points give a likelihood
above 1e7 in absolute value or a solver failure, and of the `mh_recover` cases. (The first
version of this entry said that 14 values of `pkf_branch_scan_noise.csv` exceed 1e7: wrong, they
are its 14 infinite objectives, error 320. A sweep of every CSV file under `test/parity` found no
finite OccBin likelihood above 1e7, so no existing comparison depends on the patch.) Don't edit
the installs.

**The user's decision (2026-12-22): "Initially, we can make stock 7.2 the target. But we should
implement the fixes."** So the parity reference stays stock Dynare 7.2 (CLAUDE.md, section 4): a
fixture script that reaches one of the patched lines must run the stock files (the `.orig-72`
copies) and say so in its header. And Dynare.jl implements the three fixes, each tested against
MATLAB with the patch (the installs as they are now), in the same way as a parity test.

Done 2026-12-22: `test/parity/_common/use_stock_dynare72.m` runs the stock files on a patched
install (copies of the `.orig-72` files in the temporary run folder, which precedes the path;
checked with `which` and by behaviour, `test/parity/local_fixes/stock_switch_check.txt`); a fixture
script that reaches a patched line calls it first. `occbin_nkm/scan_pkf_branches.m` and `make_pkf_noise.m` call it since 2026-12-23 (rerun of
`scan_pkf_branches.m` with the stock files: its 200 data lines equal the committed fixture bit for
bit); every other fixture script under `test/parity` that can reach a locally patched file (OccBin solver, likelihood, smoother, filters; any
MCMC; 34 scripts) calls `use_stock_dynare72()` at its top since 2026-12-23, writes the status in the header of each fixture it writes
(`# Dynare files: ...`) and prints it in its log; the launchers copy the helper into the run folder, and the scripts that copy the
install's `+occbin` package (`smoother_instrument.m`, `make_smoother_fixtures.m`) put the stock `solver.m` back. Rerun on the Mac mini
against stock 7.2: the `occbin_pkf_missing` smoother, `occbin_ivf`, `occbin_solver` (`rbc_occbin`) and the `mcmc` case `nkm_replay` give
files identical to the committed ones apart from the header lines (the MCMC draws repeat bit for bit with the same seed). The others were
rerun on 2026-12-23 (agent's runs on the Mac mini, checked by the lead: 44 launcher runs in a copy of `test/parity`, on the stock files; every committed fixture of these folders comes from the Mac mini): **the committed fixtures are what the stock files give.** Of 239 regenerated text fixtures, 220 equal the committed ones apart from the `#` header lines; the other 19 differ only in recorded run times, temporary-folder names, the line number of a script in a recorded warning, the draw count of the wall-clock-limited `local_fixes/scan_stock.txt` (38 draws instead of 177 on a loaded machine, no row found, as before), and in the three files of the two script slips below. The 27 regenerated MAT files (MCMC draws included) equal the committed ones after the 128-byte header. Two fixture scripts did not run as committed and are fixed (no fixture changes): `occbin_nkm/make_pkf_trace.m` kept only profiler entries under the install, so with the stock `solver.m` run from the temporary folder it dropped the 74 `solver` rows of `pkf_coverage.txt` (the fixed script reproduces the committed file: the stock and the patched solver run the same lines at the two points); `small_commands/make_fixtures.m` globbed the `s2h_*.mod` models added later, which belong to `make_s2h_fixtures.m`. Not rerun: `occbin_nkm/time_matlab.m` (a benchmark) and the folders created on 2026-12-23 with the helper in place. The committed fixtures carry no status line (they predate it). The launchers write into the
folder of the committed fixtures: rerun one from a copy of `test/parity` to compare without replacing them. The three fixes are in Dynare.jl (Known
discrepancies, "Local patches": the likelihood bound is on by default, with a switch for stock
7.2's behaviour, the lead's choice; the other two needed no code change, only tests).

Work of 2026-12-20 (unattended session): local `main` is ahead of `origin/main` by the commits
below and has not been pushed. `5603ccb` (the newrat commit, pushed) is the point to reset to if
any of them should be undone.

| Commit | Content |
|---|---|
| `eb78b61` | MATLAB's MCMC sampler (random-walk MH), posterior statistics, marginal density; MATLAB's `hessian.m` after newrat and the Laplace approximation; `rwmh_compute!` fixed. Bundles three features in one commit. |
| `f54d275` | Parity tests import Printf through Dynare (`Pkg.test()` failed on `main` before: `Printf` isn't a test dependency); documentation. |
| `7a3c47b` | `mcmc_jumping_covariance`; no MCMC with `mode_compute = 0` and no mode file, as MATLAB. Bundles two small features. |
| `c0b85f3` | OccBin inversion filter likelihood (`likelihood_inversion_filter`). |
| `8019b4d` | OccBin solver speed-up (bit-identical): PKF 16-18 ms, IVF 30-31 ms per evaluation (MATLAB 60-62 and 94 ms). |
| `6a52bba` | This report. |
| `9546d59` | newrat with the IVF: replay of MATLAB's first two iterations (found and fixed a bug on that branch); MATLAB's IVF penalties. |
| `668c7d2` | Benchmark of the MCMC on NKM with the PKF: MATLAB 274.7 s, Dynare.jl 82.9 s (1 thread), 47.3 s (2 threads, not like for like). Its note that newrat with the IVF is "slow, as in MATLAB" was wrong (corrected below, commit `review/followups`): MATLAB's run stops after 13 iterations, Dynare.jl's takes a longer path. |
| `e90c182` | Second solver speed-up (bit-identical): PKF 15-17 ms, IVF 29-30 ms. |
| `9864086` | Report update. |
| `5e2d81e` | newrat: MATLAB's penalty `info(2)` at Blanchard-Kahn failures (was 0.1). |
| `4b848ca` | MCMC replay with one chain (`mh_nblocks = 1`). |
| `3eebf9a` | OccBin PKF with measurement errors; the periodic-solution branch of `kalman_update_algo_1.m`. |
| `cb305df` | OccBin PKF with missing observations. |
| `2d5761e` | OccBin IVF with missing observations. |
| `bcb8b01` | OccBin PKF with an estimated measurement error (parity test only; no code change). |
| `ef8740a` | README wording. |
| `124908e` | Report. |
| `3683a69` | Review follow-ups: IVF newrat replayed over MATLAB's whole 13-iteration run; ill-conditioned draws tested or marked broken; no ratio for the 2-thread MCMC row. |

`Pkg.test()` on `main` at `3683a69` (2026-12-20): all parity suites pass (fs2000 183, OccBin
solver 1523, PKF 44 + 1 broken, OccBin estimation 5, newrat 47 + 8 broken, MCMC 80, Hessian 18,
IVF 33, PKF with measurement errors 18, PKF with missing observations 5 + 1 broken) and the run
stops at the known sparse-grid error (BASELINE.md, Error A), as before: `Pkg.test()` as a whole
does not pass.

Decisions:

Decided by the user on 2026-12-20, after this report:

- **Push**: done (`origin/main` = `7053d9b`).
- **MCMC defaults**: MATLAB's, as set in the `.mod` file when given: `mh_replic = 20000`,
  `mh_nblck = 2`, `mh_jscale = 2.38/sqrt(npar)` (scaling the standard deviations of the proposal).
  Existing `.mod` files tuned for Dynare.jl's old meaning, such as
  `test/models/fs2000/fs2000.mod` (`mh_jscale=2.5`), now propose much wider steps.
- **Threads**: the chains run in parallel by default when Julia has several threads.
- **Mode file**: read both MATLAB's `_mode.mat` and Dynare.jl's saved contexts. MAT.jl added as a
  dependency for the `.mat` files (it brings HDF5_jll; `using MAT` takes about 0.6 s of the 7 s
  `using Dynare`).

`Pkg.test()` on branch `mcmc-defaults-modefile` at `ae75509` (2026-12-20): all parity suites
pass (as at `3683a69`, plus mode_file 40) and the run stops at the known sparse-grid error, as
before.

Decided by the user on 2026-12-21:

- **Test models.** No mode search on the original `fs2000.mod` in `test/parity/fs2000_likelihood`
  (its posterior has no mode; the fixed-point checks stay; done the same day). The `fs2000`
  case of `test/parity/csminwel` stays (it compares the search with MATLAB's step by step).
  `fs2000_rho005` stays as the small, fast estimation model of the existing tests. **New tests are
  built on SW2007 and NKM**, and the user wants the testing to move to those two models soon:
  when a suite built on fs2000 is next reworked, give it SW2007 (or NKM for OccBin) cases with
  MATLAB fixtures rather than more fs2000 ones.

Decided by the user on 2026-12-22:

- **Temporary terms stay off by default** (`notmpterms`; `usetmpterms` for large models). The
  proposal stays on branch `tmpterms-default` (`e76053c`), not merged.
- **Branches.** A branch that has been merged into `main` is deleted, on the Mac mini, the Mac
  Pro and the fork; superseded candidates too. Done for `occbin-smoother`, `lre-matlab-pencil`
  and `lre-matlab-pencil-2`.
- **Clones of the sibling-package forks** live in `sibling-packages/` inside this checkout (ignored
  by git; moved from the GitHub folder on 2026-12-22 at the user's request). The pins in
  `[sources]` still name the forks by URL and commit.
- **Preprocessor: towards 7.2** (the user's direction). Step 1 is in place since 2026-12-22:
  Dynare.jl accepts the stock 7.2 binary through `DYNARE_PREPROCESSOR` ("Running with the Dynare
  7.2 preprocessor binary" under Known discrepancies). Step 2, a packaged 7.2 build, is open.
  **Survey for step 2, 2026-12-27** (lead; source read from a clone of `git.dynare.org/Dynare/preprocessor` in the
  scratchpad, nothing built yet):
  - The preprocessor of Dynare 7.2 is commit `991946e9` of that repository (the submodule of Dynare's tag `7.2`; branch
    `7.x`, which is 20 commits further). The repository has no 7.x tag for Julia: its newest is `julia-7.0.0`
    (`e4ba4611`, the pinned build), whose base `ebe33e3d` (2025-06-27) is an ancestor of 7.2, 225 commits back.
  - The six Julia-only commits replayed on `991946e9`: `74b55841` (threads in the build), `1f183ba1` (undefined symbols
    in `steady_state_model`) and `e4ba4611` (`initval` after `endval`) apply as they are; `7d3a9984` (`nonstationary`)
    and `e2025a38` (the `steady_state_model` warning) conflict in one line each, resolved by keeping 7.2's line
    (`ENDVAL_STEADY_NOCHECK` in the token list; `'\n'` for `endl`); `801575c5` (parameter-derivative files) conflicts
    with 7.2's new format of these files and is dropped: Dynare.jl reads none of them. The result is 16 added lines
    in 5 files. Not compiled.
  - The build needs meson (>= 1.3), ninja, flex, bison >= 3.2, the headers of Boost (algorithm, graph, tokenizer,
    xpressive: no compiled Boost library) and a C++20 compiler. The Mac Pro has all but Boost (Homebrew meson 1.13,
    ninja, bison 3.8, clang 23); the Mac mini has only flex and Apple's clang 17 (its bison is 2.3). Neither has
    Docker, which a BinaryBuilder build of a jll for every platform needs (a Linux machine or a CI service).
  - Phases 5 and 6 don't wait for it: the stock 7.2 binary is selectable (`DYNARE_PREPROCESSOR`).
  **Step 2, a local build: done 2026-12-27** (with the user's yes for the installs and the builds). `preprocessor/`
  holds the build script and the five replayed commits as patches (`preprocessor/README.md`); the binary is
  `preprocessor/build/dynare-preprocessor` (ignored by git), used only when `DYNARE_PREPROCESSOR` names it: the pin
  and the default are unchanged.
  - Built on the Mac mini (Apple clang 17, 20 seconds) and on the Mac Pro (one minute; its SDK's libc++ needs
    `-fexperimental-library` for `std::jthread`, which the script adds). Installed with Homebrew for it: meson, ninja,
    bison and boost on the Mac mini (with Python 3.15 and OpenSSL 4 as dependencies: `python3` of Homebrew is now 3.15),
    boost on the Mac Pro (compiled from source: Homebrew has no bottles for Intel any more).
  - All 1122 `.mod` files under `test/` through the three binaries on the Mac mini (`language=julia json=compute
    notmpterms`): the stock 7.2 binary accepts 924, the new build these and the six files with Julia-only syntax
    (930), the pinned build 907. On the 924, `model/json` and `model/julia` of the new build are byte-identical to the
    stock binary's. The new build rejects one file that the pinned build accepts (`s17_solver_without_setup`, which
    MATLAB rejects too) and accepts 24 that the pinned build rejects (7.2 options).
  - Different from the stock binary (corrected 2026-12-28: `model_info` now reads the block bytecode, and on Dynare's test suite 332 of 802
    models have other blocks, see "`model_info` and `model_diagnostics`"): the bytecode files, and for 59 models the block
    decomposition that the preprocessor prints (for example 7 feedback variables against 5): the stock binary is
    built with GCC, this one with clang, and the heuristic depends on the standard library's containers. A MATLAB
    Dynare run with `block` would get other blocks from this build. The warning about variables that
    `steady_state_model` leaves out is not printed (patch 0004).
  - The tests that depend on the binary probe two properties with `Dynare.preprocessor_accepts` instead of
    assuming one (`test/parity/preprocessor_binary.jl`: `PP_72`, the options of Dynare 7.2; `PP_JULIA_SYNTAX`).
  - Full suite at `3072131` with the pinned build and with the new one, on the Mac mini (Julia 1.12) and on the Mac Pro
    under Julia 1.13 and 1.10: 90 test sets pass in the six runs. With the pinned build the counts are those of the
    batch before (plus 7 checks of the preprocessor set); with the new build 24 checks that are `@test_broken` for
    the pinned build pass (perfect foresight 10 to 2 and 13 to 0, Smets and Wouters coverage 2 to 0, the diffuse
    smoother set 2 to 1), and `stoch_simul` has 3 more checks (`dr = aim`).
  - Open: a package of it for every platform (a jll through BinaryBuilder needs a Linux machine or a CI service), and
    whether it becomes the default.

Asked by the user on 2026-12-22, the lead's recommendations, all approved by the user the same day:
- Ill-conditioned test points: replace the platform-specific `@test_broken` marks by a
  criterion fixed in advance, as pydynare does: the gap must be within 10 times the movement
  of MATLAB's own result when the parameters move by 1e-13 (measured by the fixture script and
  stored with the fixtures), with the usual 1e-9 as floor; only for points listed as ill
  conditioned.
  **In place since 2026-12-22** (`test/parity/measured_noise.jl`): a listed point passes when
  `|Julia - MATLAB| <= 10 move + 1e-9 max(1, |MATLAB|)`, where `move` is the largest change of
  MATLAB's own result over 4 runs with every parameter `p` replaced by `p (1 + 1e-13 s)`
  (`s = ±1` from the recorded seed 20261222; a zero parameter gets `1e-13 s`). The folder's MATLAB
  script measures it on the machine of the fixtures, and its base run must reproduce the committed
  fixture bit for bit. The factor 10, the 4 runs and the 1e-13 are fixed. A point may be listed
  only if `10 move` exceeds the plain bound (the tests check it), and the tests check that the
  noise file and the fixture come from the same kind of machine. Points not listed keep the plain
  rule. It replaces platform conditions and blanket `@test_broken` marks in three suites:
  - `occbin_nkm/test_occbin_pkf.jl`: prior draws 7, 37 and 47 of the PKF scan, now checked one by
    one (`make_pkf_noise.m`, `pkf_branch_scan_noise.csv`). M4, Julia 1.12: gaps 8.9e-5, 8.6e-6 and
    8.3e-7 against bounds 1.0e-3, 2.1e-4 and 2.2e-5; the file gives 54 pass, 0 broken (44 and 1
    before).
  - `estimation_options2/test_estimation_options2.jl`: `mode_check` of fs2000 at `alp = 0.68` and
    `0.74` (`make_noise.m`, `fixtures_mode_check_noise.csv`). M4, Julia 1.12: gaps 2.1e-7 and
    1.2e-3 against bounds 9.9e-4 and 0.86; the file gives 832 pass, 5 broken (818 and 6 before).
    Mac Pro, Julia 1.13: gaps 2.6e-5 and 4.1e-3, inside. **Mac Pro, Julia 1.10: `alp = 0.74` is
    outside MATLAB's measured noise** (log posterior 506.82 against 577.87, a gap of 71 against
    the bound of 0.86): `@test_broken` on that platform only, a genuine open discrepancy (the
    QZ of that Julia's LAPACK returns another root near 0.99); 0.68 is inside there (2.3e-5).
  - `dsge_mod_sweep/test_dsge_mod_sweep.jl`: the list `SW_ILL_CONDITIONED`. The moves were
    measured on the Mac Pro, the machine of the sweep fixtures (`run_matlab_noise.sh`,
    `fixtures/noise/<id>.csv`; orders 1 and 2 reproduce the fixtures bit for bit, order 3 uses
    the fixture base except for Kiyotaki-Moore, which repeats exactly). Outcome (Julia 1.13 on
    the Mac Pro, Julia 1.12 on the M4): **inside MATLAB's measured noise**, and listed:
    Kiyotaki-Moore (1997) at orders 1 and 2 and Guerrieri-Iacoviello (2015) at order 3.
    (Update 2026-12-23: Caldara et al. and Garcia-Cicco et al. at order 3 pass the plain tolerance since the
    k-order solver's own first order is used, as in MATLAB; Caldara at orders 1 and 2 and Kiyotaki-Moore at order 3
    stay broken, diagnosed as rounding and conditioning: Known discrepancies, "diagnosed".)
    **Outside it**, so taken out of the list and `@test_broken` as genuine open discrepancies:
    Caldara et al. (2012) at every order (orders 1 and 2 are just inside on the Mac Pro, a gap
    of 9.6e-10 against a bound of 1.0e-9, and outside on the M4, 4.8e-9 against 2.7e-9; at
    order 3 no entry is listable), Garcia-Cicco et al. (2010) at order 3 (5.7e-8 in `ghxxu`;
    1.07e-9 in a `ghx` entry whose move is 1.3e-12) and Kiyotaki-Moore at order 3 (e.g. 3.4e-9
    in a `ghu` entry whose move is 1.8e-12). Andreasen (2012) at order 3 is measured but not
    run (compile time).
  **Lead's decision, same day: the base of the move at order 3.** MATLAB's order-3 solution does
  not repeat itself bit for bit (see the sweep section), so its base run cannot reproduce the
  fixture. For an order-3 case of the sweep, the base of the move is then the committed fixture
  value, and MATLAB's run-to-run spread counts as part of its noise, but only if every lower-order
  case of the same model reproduced its fixture bit for bit in the same session (status
  `ok_fixture_base`; the unperturbed re-solves are stored as audit rows). Formula and constants
  are unchanged. Orders 1 and 2 never use it.
  Outside the criterion, unchanged: the end points of searches (`csminwel/test_csminwel.jl`,
  `newrat/test_newrat.jl`, `occbin_nkm/test_occbin_estimation.jl`), which have no principled check
  yet; and the kurtosis of Caldara et al. in `stoch_simul/test_stoch_simul.jl` (broken on x86_64),
  where the criterion applies but only two of the twelve variables are listable: to check on the
  Mac Pro which variable carries the 1.5e-9 gap before changing the test.
- fs2000: no wholesale rebuild. Of the 18 parity suites whose files name fs2000, 15 also name
  SW2007 or NKM (a count by file search, not a review of each case); `mcmc_options` and
  `mode_file` have fs2000 only and get SW2007 cases first (`fs2000_likelihood` has its SW2007
  counterpart in `sw2007`). fs2000 stays as the small fast model.
- Extended path: keep MATLAB's homotopy; restore x01 to x03 with the complex-arithmetic
  fallback (in place since 2026-12-22: "Model evaluations that leave the real domain" under
  Known discrepancies). Seed: start each run from seed 0, as MATLAB (in place since 2026-12-22: the
  `set_dynare_seed` row). `riccati_tol`: MATLAB's default 1e-6
  (in place since 2026-12-22, see "Steady-state Kalman filter" under Known discrepancies).

Still open:
- **Saved contexts**: fields were added to `EstimatedParameters`, `EstimationResults`,
  `OccbinSetup` and `OccbinDM`, so contexts serialized before these commits (e.g. used as
  `mode_file`) will probably not deserialize.
- **Blanchard-Kahn penalty**: checked against MATLAB for code 4 (indeterminacy) at four NKM
  points only; code 3 follows the same formula but no MATLAB point exercises it.
- **Preprocessor**: the pinned `DynarePreprocessor_jll` predates Dynare 7.0 (it rejects `skew`)
  and no 7.2 build is registered. The stock 7.2 binary can be selected with
  `DYNARE_PREPROCESSOR` (2026-12-22); a packaged 7.2 build that keeps the Julia-only syntax is
  still to be made (it needs a Linux build machine or a tag from the Dynare team).

- **Ramsey steady state** (2026-12-27; agent's port, inspected by the lead: the MATLAB script rerun by the lead gives
  the committed fixtures, the tests pass with the pinned preprocessor and with the 7.2 build):
  - *Dynare.jl solves where MATLAB stops, in two cases* (both tested against the MATLAB steady state of the same model
    written so that MATLAB solves it). (a) With several free variables `dyn_ramsey_static.m` (lines 152-154) takes
    as residual the last row of an R factor without pivoting: if the first first-order conditions, in the order of
    declaration, don't determine the multipliers, it is a constant and MATLAB stops with info 81 (`growth2.mod` with
    `var c k n y z`; it works with `var z c k n y`). Dynare.jl tries MATLAB's residual, then searches again with the
    conditions reordered. (b) A `steady_state_model` block without `instruments` that leaves variables out: MATLAB
    stops with info 85; Dynare.jl solves for the others numerically, as it does for other models and as it did
    before (`test/models/nk_ramsey/nk_ramsey_3.mod`). A candidate for a report to the Dynare team: (a).
  - `solve_algo = 0` is `fsolve` of the Optimization Toolbox in MATLAB and `trust_region.m` in Dynare.jl: the steady
    state is 5.4e-9 apart on the one case (`@test_broken`, 3 checks).
  - MATLAB's solvers stop at residuals of 6e-6, so its Ramsey steady state depends on the start (`c` moves by 3e-7
    between two starts of `ramsey_ex.mod`), and `stoch_simul` computes it again: the port reproduces MATLAB's iterations
    (finite-difference Jacobians with MATLAB's steps, `solve1.m`, `csolve.m`) and remembers the start of the last
    solve (`context.workspaces[:ramsey_start]`), so that a second `stoch_simul` gives MATLAB's value.
  - The random branches (a start with non-finite residuals, `csolve`'s random search) use Julia's draws, not MATLAB's.
    `solve_algo = 6` stops at complex residuals where MATLAB goes on (both tested cases fail in both); `solve_algo = 3`
    is still an error.
  - The installed `examples/optimal_policy/nk_ramsey_osr.mod`: the formula for `C` in its block lacks the factor `phi`,
    so the block solves the model only at `pi = 1`; from another start of `R` MATLAB stops with info 85, and Dynare.jl too.
  - pydynare #323 confirmed in MATLAB (a block with complex values gives info 85, never 86: `evaluate_steady_state.m`
    line 111 tests the multipliers); Dynare.jl gives 85. #321 confirmed: a fault of Dynare's own test file
    (`neo_growth_ramsey_foresight.mod` looks for a results file in the wrong folder), nothing to port.
  - Manual against code: the manual doesn't say that `maxit` and `nocheck` of `steady` have no effect with
    `ramsey_model`; `get_error_message.m` advises "Try increasing maxit" for info 87, which cannot help.
  - Not tested: estimation, homotopy, perfect foresight, `endval` and `varexo_det` with a Ramsey model (they reach the
    new code); `resid` with a Ramsey model prints other equations than MATLAB, as before. `ModFileInfo` has a new field
    (`ramsey_instruments`): contexts serialized before this commit will probably not deserialize.

- **Planner's objective** (2026-12-27; agent's port, inspected by the lead: the MATLAB script rerun by the lead gives
  the committed fixtures; 834 checks pass and 7 are `@test_broken` with the pinned preprocessor and with the 7.2 build):
  - *Broken, 4 checks:* models without any lead or lag (`no_state_*`) can't be built by Dynare.jl, whatever the command
    (`Model()` calls `assemble_lead_lag_incidence_0`, which doesn't exist; nor does `..._2`, for purely forward models). [Fixed 2026-12-28: models without lags are built, see "Models without lags or leads".]
  - *Broken, 3 checks, the unconditional welfare at order 2 near a threshold:* MATLAB replaces the NaN moments of
    nonstationary states by 1e7 (`options_.huge_number`), so the value jumps when a variable changes side.
    `gali64_lq_1` and `gali64_lq_3` (Gali 2015, chapter 6.4): `th_autocovariances.m` tests `abs(ghx*u) < 1e-11` on numbers
    that are 0 up to rounding (5.3e-12 in MATLAB, 1.02e-11 in Dynare.jl on the M4): MATLAB 330.38, Dynare.jl 6e5. The
    same with the older first-order solver (`LRE_DEFLATION=0`). `ex_qz_edge_o2`: a root of 0.95 with `qz_criterium =
    1.05`, exactly the limit `2 - qz_criterium`: stationary in MATLAB, a unit root in Dynare.jl on the M4 (Julia
    1.12) and on the Mac Pro under Julia 1.10; under Julia 1.13 on the Mac Pro the rounding falls as in MATLAB and the
    check passes (the test branches on the platform). There the two Gali cases are 4.5e-7 and 5.9e-9 from MATLAB
    (1.1e-7 and 0.07 under Julia 1.10): the value is ill conditioned even when no variable changes side. The
    conditional values of the three cases pass everywhere. The same limits decide `stoch_simul`'s theoretical moments.
  - *MATLAB fault, not reproduced:* `get_initial_state` uses a position in the list of the periods of all deterministic
    shocks as the number of a shock: after a shock over several periods (`periods 1:4`) MATLAB takes another shock
    silently, or stops. Dynare.jl uses the shocks of period 1 and warns; tested against MATLAB's values for the same
    shocks written period by period. A period-1 shock on a `varexo_det`: an error in Dynare.jl (by MATLAB's code its
    value goes to the `varexo` of the same number; not run). A candidate for a report to the Dynare team.
  - `model(linear)` with an objective that is not quadratic, at order 2: MATLAB solves at order 1 and stops (no
    `ghxx`); Dynare.jl's `stoch_simul` doesn't read the option `linear` and solves at order 2, which gives MATLAB's
    values without the option.
  - With `periods > 0` in `stoch_simul`, MATLAB's conditional welfare uses the first random draw of the simulation
    (`oo_.exo_simul(1,:)`): the installed `nk_ramsey_osr.mod` depends on the seed. The tests give MATLAB's draw to Dynare.jl.
  - MATLAB's second-order conditional welfare comes from the fixed-point Lyapunov iterations of `lyapunov_symm.m`
    (method 3), stopped at 1e-10 and started from the solution of the previous call: ported as it is
    (`lyapunov_symm_fixed_point!`, state in the context).
  - `hp_filter` with a linear-quadratic model at order 2: MATLAB's unconditional welfare uses the filtered
    variances. Reproduced.
  - A `steady` before `ramsey_policy` fails in both programs (the preprocessor assigns the discount factor only at
    the command). Dynare.jl sets `has_ramsey_model` before the first statement, as MATLAB's driver sets
    `options_.ramsey_policy`.
  - A `shocks` block with period 0 raised a `BoundsError` (`ramsey_histval.mod`): fixed; period 0 has no place in
    `work.shocks`, which starts at period 1, and stays in the declared shocks.
  - Manual against code: above order 3 the manual says that only the welfare with steady-state multipliers is
    computed; the code computes both at every order above 2 (read, not run). pydynare #626: repaired; #810 and #872
    concern `k_order_welfare` (order 3 and above), not run.
  - The JSON writes `normcdf(x, mu, sigma)` as MATLAB does; the generated Julia files write `normcdf(mu, sigma, x)`
    as StatsFuns does.
  - Not tested: `osr` or other use without a Ramsey model, `estimation` before the command, `varexo_det`, perfect
    foresight with expectation errors, `loglinear`. `ModelResults` has a new field (`planner_objective_value`):
    contexts serialized before will probably not deserialize.

- **Discretionary policy** (2026-12-27; agent's port, inspected by the lead: the two MATLAB scripts rerun by the lead
  give the committed fixtures; 16429 checks pass and 2 are `@test_broken` with the pinned preprocessor, 17047 and 2 with
  the 7.2 build, which has one more case):
  - *MATLAB fault, not reproduced (pydynare #324, confirmed):* with one equation and several instruments the engine
    takes the first instrument for the lagged one: another rule, without a message. Dynare.jl gives the intended rule,
    tested against MATLAB on the same model with a second equation that changes nothing. A candidate for a report.
  - *MATLAB fault, not reproduced:* `evaluate_planner_objective` after a `discretionary_policy` without `order = 1`, for
    a nonlinear model, stops ("Unrecognized field name "ghxx""): `discretionary_policy.m` restores `options_.order`,
    and the test for the second-order formulas comes before the one for discretion. Dynare.jl uses the
    linear-quadratic formulas. A candidate for a report.
  - *MATLAB fault, reproduced so that the iterations match:* where the doubling algorithm diverges, the fallback
    `SylvesterHessenbergSchur` is called with `beta*H1'` but solves `v = d + g'*v*h`: it uses `H1` in the place of
    `H1'` (checked by running MATLAB's own routine: residual 1.6e-15 with `g'`, 0.15 with `g`). It changes the path of
    the iterations and can change the outcome at the default `qz_criterium` (corrected 2026-12-28: on the 3-equation problem of
    `upstream-reports/dynare-7.2/9_discretion_sylvester_fallback` the installed engine ends with info 62 where the corrected one finds a
    stable rule that satisfies the model; a random search also gave the opposite case). Reached in 34 of the 98 random
    problems. Not in pydynare's list. Report drafted.
  - #320 confirmed: when both Sylvester solvers fail MATLAB stops on an unset output; Dynare.jl has its own message.
    #322 confirmed: the test of the order in `stoch_simul.m` can't fail; the preprocessor rejects `order > 1` and
    `loglinear` before.
  - *Broken, 1 check:* a random problem whose iterations neither converge nor diverge (`plain_13`): rounding
    differences grow from 1e-16 to 1e-2 in 2000 iterations, then MATLAB meets a NaN (info 63) and Dynare.jl reaches
    `maxit` (info 61). Another machine may give MATLAB's code by chance.
  - *Broken, 1 check:* the options `irf`, `periods`, ... of a first command hold for the next ones in MATLAB
    (`options_`), not in Dynare.jl, where `stoch_simul!` builds its options anew for each command (`dennis_twice_irf`:
    10 periods against the default 40). `discretionary_tol`, `maxit` and the start of the iterations do hold.
  - `steady` without a block: the static model has fewer equations than variables. Dynare.jl keeps the start values
    if they solve it, or takes zero, or stops; MATLAB may return another solution of the underdetermined system.
  - `maxit`: MATLAB tests it before the convergence, so a rule found at iteration `k` needs `maxit >= k`. A second
    command without `planner_discount` sets the discount factor back to 1 (the DSGE_mod files do this): the welfare is
    then Inf or NaN, in both programs.
  - Preprocessors: the pinned build rejects `planner_discount_latex_name`; nothing else differs on the 91 cases.
  - Manual against code: `loglinear` is a syntax error and `order > 1` is rejected, although the manual gives "the same
    options as `ramsey_policy`"; the objective must have zero first derivatives at zero, not at the steady state; it
    isn't said that `instruments` is required, nor that a second command starts from the first solution.
  - `Model()` builds a model without lags (purely forward or static) only when the file has `discretionary_policy`
    (as a model with a lag that no variable has); for the other commands such models stay unsupported.
  - Not done: estimation under discretion (`dennis_1_estim*.mod`): it needs the solver in the likelihood's path, the
    infos 61 to 66 as penalties, and a decision on MATLAB's `persistent` start, which makes the likelihood depend on
    the point before. Not tested: `endval`, `mshocks`, `forecast` after the command, filters other than `hp_filter`;
    the text of `resid` and of the printed steady state against MATLAB's.

- **First-order solution of the static variables: a matrix used without a value (fixed 2026-12-27).** Found by the
  agent that ported `osr`, confirmed and fixed by the lead in the LinearRationalExpectations fork (`88fe59f`, pinned).
  `add_static!` filled only the columns of the dynamic variables present at the current period of a workspace matrix
  allocated without a value (code of 2022, not of the port). In a model with a static variable and a dynamic variable
  that appears only with a lag and a lead, the rows of `ghx` of the static variables depended on what was in memory:
  right in most runs, wrong in some (the agent measured 16 of 300 solutions of one model). Models where every dynamic
  variable appears at the current period were not affected. Test in the package (`test/static_not_current_test.jl`:
  it fails on the old code); the package's tests pass on the Mac mini.

- **Optimal simple rules** (2026-12-27; agent's port, inspected by the lead: the two MATLAB scripts rerun by the lead give
  the committed fixtures and noise measurements; 9563 checks pass and 1 is `@test_broken` with the pinned preprocessor,
  13769 and 1 with the 7.2 build, which accepts 16 more cases):
  - *The searches are ill conditioned* (39 cases, listed by cause: every search of csminwel that makes steps): the gradient is a
    difference divided by 1e-6, so the objectives, which agree to 1e-14, give gradients that agree to about 1e-9, and the search amplifies it.
    Compared with the measured-noise criterion (`make_noise.m`; MATLAB's own optimal parameters move by 3e-10 to 6e-6 in most cases). All 39 pass
    (largest gap 0.41 of the bound, M4), also on the Mac Pro under Julia 1.13 and 1.10. One number of evaluations differs there
    under Julia 1.10 (`taylor_steady_numerical`, 133 for 135): the count is outside the criterion, `@test_broken` on that set-up.
    For `basic`, `planner_costpush`, `planner_suite` (bounds larger than the parameters) and `union_long` (20 %) the criterion says
    little. With MATLAB's values Julia's csminwel makes MATLAB's search: same values, counts, exit flags and messages; seven of the 51 replays
    are ill conditioned too, by the updates of the inverse Hessian (measured with MATLAB's csminwel, its start and initial inverse Hessian nudged).
  - ***MATLAB's finite loss for a nonstationary variable is a fault**, not reproduced:* `get_variance_of_endogenous_variables.m` takes a
    variable for stationary when any of its loadings on the unit-root vectors is zero (`any`, where `all` is meant). With two unit roots or more a
    random walk with a weight gets a finite variance, although it is infinite, and `osr` minimizes a number without meaning (MATLAB's own
    `stoch_simul` then gives NaN for it). Dynare.jl gives the penalty of an infinite loss, as MATLAB with one unit root. Not in
    pydynare's list. A candidate for a report.
  - *MATLAB fault (pydynare #90, confirmed):* `run.m` tests `info~=0` on a vector of four elements of which one is zero, so a
    start without solution is not reported. Both programs go on from the penalty 1e8; Dynare.jl warns. The search leaves such a region only when
    a step of its line search lands on a point with a solution, because the penalty of a new point is added to the value of the current one.
  - *MATLAB's test "some variables don't appear as current"* (`~M_.lead_lag_incidence(...) > 0`) is true only if no variable at all
    is current: it can't fire in a model that can be written. Ported as it is (tested: `not_current` runs in both).
  - pydynare #977 ("Bad initial parameter.") can't happen in `osr`: `osr.objective` always returns the exit flag 1. #18 (analytic
    gradient) and #19 (`numgrad3_`) are in branches that Dynare.jl rejects. #22, #25, #26 and #975 concern optimizers not ported
    (#26, the wrong prefix of a warning, #22 and #975 seen in the source; #975 means that `opt_algo = 101` can't optimize one
    parameter); #20, #21, #23 and #24 optimizers that `osr` rejects.
  - The options of `osr` hold for the next `osr` commands, as in MATLAB (`opt_algo`, `optim`, `maxit`, `tolf`, `silent_optimizer`,
    `huge_number`, and `order`, also from an earlier `stoch_simul`). The options of `stoch_simul` (`irf`, ...) don't (known). `optim` of an
    `estimation` command in the same file isn't passed on to `osr` (it is in MATLAB, by the code; not run).
  - csminwel's random numbers go on from one `osr` command to the next, as MATLAB's stream does (tested: `two_draws`); draws made by other commands in between
    are not followed.
  - The penalty of a point where the numerical solver finds no steady state in complex numbers isn't MATLAB's (one point, broken).
  - `ModelResults` has a new field (`osr`), and `DynareSteadyStateError` too.
  - Preprocessors: the pinned build rejects `osr` with a `planner_objective`; it doesn't add `optimal_policy_discount_factor` with
    `optim_weights`. Both reject `loglinear` as an option of `osr`, a pair given twice in `optim_weights`, `osr` without `osr_params` or
    without an objective, and `osr_params_bounds` before `osr_params`.
  - Manual against code:
    - the manual's own example (`osr y;` in a linear model with `optim_weights`) stops: "OSR without planner_objective only supports
      order=1", because the default order is 2 (`order_default`);
    - `opt_algo = 11` is rejected too (the manual excludes 5, 6 and 10);
    - `osr_params_bounds` can't be used with 5, which the manual lists;
    - "accepts the same options as `stoch_simul`": not `loglinear`;
    - `tolf` is rounded to five significant digits (`num2str`), and `maxit` and `tolf` override the same keys of `optim`;
    - "unit roots in y are not allowed" doesn't concern the variables without a weight; a weighted one gives no error, only the penalty.

- **CMA-ES (`cmaes.m`, the optimizer of `mode_compute = 9` and `opt_algo = 9`)** (2026-12-27; agent's port, inspected by the lead: the
  two MATLAB scripts rerun by the lead give the committed fixtures and noise measurements; `test/parity/cmaes`, 1299 checks pass with
  both preprocessors on the M4). `osr(opt_algo = 9)` and `estimation(mode_compute = 9)` call it since the same day (below).
  - *Ported:* what a call from Dynare can reach (the case 9 of `dynare_minimize_objective.m`): the initial deviations from the bounds,
    the penalty of the bounds, every stopping criterion, the resampling at NaN, the final evaluation of the mean, Dynare's exit flag.
    Left out, not reachable from Dynare: restarts, noise handling, active CMA, `DiagonalOnly`, the output files and plots. Reachable and
    an error in Dynare.jl: 1000 parameters or more, `'CMAESResume',1` (stops in MATLAB too: no call of Dynare writes the file it needs),
    a string as the value of a numeric key of `optim` (MATLAB evaluates `'MaxIter','2+N'`). `./signals.par`, with which a user can stop
    MATLAB's search, is not read.
  - *Random numbers:* MATLAB's `randn` isn't reproduced, so a search of Dynare.jl ends at MATLAB's optimum only up to the tolerances.
    The test replays MATLAB's draws: 52 analytic cases (1 to 8 parameters) and 3 `osr` objectives with bounds agree at each generation
    below 1e-11 outside the ill-conditioned list, with equal counts, exit flags and stop flags. The draws are stored as `B*z` (`B`: the
    eigenvectors of the covariance matrix), because the signs of eigenvectors and the basis of a repeated eigenvalue depend on LAPACK;
    `cmaes.m` uses `z` only through `B*D*z` and `B*mean(z)`.
  - *Ill-conditioned searches* (8 cases, listed by cause: curvatures or initial deviations 1e6 or more apart, kinks or no minimum with
    the tolerances at 0, several last points with the same loss up to rounding): compared with the measured-noise criterion, MATLAB's
    own search nudged by 1e-13 on the same `B*z`. Four of them miss the plain rule on the M4 (`scales_wide` from generation 4, 82
    generations for MATLAB's 86; `scales`; `ellipsoid_extreme`; `osr_one_param` in the returned point only, 1.6e-8). For these cases the
    numbers of generations and evaluations go through the criterion too (MATLAB's own move by 4 or 5 generations; for `scales_wide`
    the bound, 40 generations, asserts little), and the generations after the end of the shortest nudged run are not compared.
    On the Mac Pro (x86_64, Julia 1.13 and 1.10) the generations of `scales_wide` fail the criterion (one entry of 1230 at 2.0 times its
    bound): `@test_broken` there; its end and the seven other cases meet it on both machines.
  - ***MATLAB faults**, all in Dynare's own code:*
    - equal bounds for one parameter among several: the loop of `dynare_minimize_objective.m` on `H0` never ends (run alone in MATLAB
      with a limit of 1e6 steps). Dynare.jl: an error;
    - equal values stop the search too early: cmaes.m means to stop when a generation has equal best values in more than a third of the
      last generations, but its record starts with zeros, so during the first `3*(10 + N)` generations the first time is enough (exit
      flag -1). A start in a region without solution can end at generation 1. Reproduced (cases `flat`, `inf_start`);
    - `dynare_minimize_objective.m` turns off two warnings by identifiers that cmaes.m doesn't use, so MATLAB displays them (66 times
      in the case `inf_region`). Dynare.jl warns once;
    - `optim_info.funcCount` leaves out the evaluations that returned NaN; its added 1 is the final evaluation of the mean, not "the
      initial function evaluation" of the comment. The same count in Dynare.jl.
  - pydynare #25 (every call draws `rand(10,1)`) confirmed in MATLAB; #797 and #798 can't be reached from Dynare (read, not run).
  - *In the commands* (`test/parity/cmaes_commands`; agent's wiring, inspected by the lead: the MATLAB scripts rerun by the lead give
    the committed fixtures; 1257 checks pass with the pinned preprocessor and 1711 with the 7.2 build, M4). With MATLAB's draws
    replayed every search uses exactly MATLAB's draws, with equal counts, exit flags and stop flags. `osr`: 19 cases that run and 6
    errors (the installed example, the test suite's bounds and four-command files, optima at a bound, starts outside the bounds and
    without a solution, planner objectives), largest gap 1.1e-12 outside `one_param` (the returned parameter, 1.6e-8).
    `estimation`: 7 cases, Smets and Wouters with 4 and 5 parameters (complete and short searches) and NKM with the piecewise Kalman
    filter (4 generations with `prior_trunc = 0.2`: far from the mode MATLAB's filter takes minutes for a few evaluations); the value
    at the mode within 1e-13 relative on Smets and Wouters and 7e-11 on NKM. Five cases are ill conditioned, listed by cause
    (`one_param`, `sw_four_all`, `sw_five_all`, `sw_four_trunc`, `nkm_iter`; the test checks that no other case is listable), largest
    gap 0.10 of the bound. The moves are measured from the fixture over the 4 perturbed runs (the lead took out a fifth sample, the
    unperturbed replay, that the agent had added). The Hessian after every search goes through the criterion entry by entry, with the
    1e-6 of `test/parity/hessian` as plain tolerance (by cause: second differences of a value of about 1000 over the square of the
    step; `sw_four_all` is at 4.1e-6 of MATLAB's, 0.10 of its bound).
  - CMA-ES gets the objective itself, without csminwel's penalty: 1e8 without a solution in `osr`, `Inf` in `estimation` (NaN values
    would be drawn again and not counted).
  - The draws come from Julia's default generator, seeded at each run and by `set_dynare_seed`: the same file gives the same bits
    (tested), another seed another search. With Dynare.jl's own draws six cases with 5 seeds each, and the default run of every
    complete case, end within 4e-10 of MATLAB's value (asserted: 1e-6; `TolFun` is 1e-7). A csminwel search after CMA-ES in the same
    file doesn't have MATLAB's uniform draws (MATLAB's stream has moved); not tested.
  - `estimation` prints the generations only with `verbosity` in `optim`, as with 4, 5 and 8 (MATLAB does by default); `osr` prints them
    by default, as MATLAB. `silent_optimizer` as an option of `estimation` was an error until 2026-12-28 (E12), as with the other optimizers.
  - *Behaviour of MATLAB kept:* with `osr`, a start in a region without solution ends the search at generation 1 when enough points of
    the first generation have the value 1e8 (`equalfunvals`), and the `stoch_simul` at the end stops (`start_no_solution`). A lower
    bound above the upper one: both stop, MATLAB with "Initial search volume (SIGMA) must be greater than zero".
  - Not tested with `mode_compute = 9`: an MCMC, the diffuse or inversion filter, `loglinear` (the code after the search is shared); a
    complete search on NKM. For files with several searches only the last is compared generation by generation.
  - Manual against code: `'SaveFiles'` "Default: 1", but no file is written by default or with 1; `'MaxIter'` has no default in the
    manual (it is `1e3*(N+5)^2/sqrt(4+floor(3*log(N)))`); `'SaveVariables'` is not a key of `optim` (a warning, no effect).

- **Dynare's simplex optimizer** (`mode_compute = 8`, `opt_algo = 8`; 2026-12-27; agent's port, inspected by the lead: the two MATLAB
  scripts rerun by the lead give the committed fixtures and noise measurements). Ported from
  matlab/optimization/simplex_optimization_routine.m and the case 8 of dynare_minimize_objective.m. On 46 analytic cases the port asks
  for MATLAB's points bit for bit, with MATLAB's values of the objective and with its own; the recorded searches of `osr` and of
  `estimation` replay bit for bit on MATLAB's values. `estimation`: Smets and Wouters with 4, 5 and 36 parameters (the longest search
  makes 6755 evaluations) and NKM with the piecewise Kalman filter end at MATLAB's mode at 1e-9, with the same counts.
  - ***MATLAB fault**, not in pydynare's list (confirmed by a run):* a zero element of the start whose first step (`zero_delta`) has no
    solution makes MATLAB loop for ever: `simplex_initialization` tests `y(j)~=0` after the step, so it divides `delta(j)`, which isn't
    used, instead of `zero_delta` (stopped after 2000 evaluations of 3 distinct points). Dynare.jl divides `zero_delta`. Only with
    objectives that return the exit flag 0 (`estimation`). A candidate for a report.
  - *MATLAB fault (pydynare #22, confirmed):* `contraction_parameter.random` isn't read, `expansion_parameter.random` is. No option of
    Dynare sets these fields; the random branches are ported and tested by direct calls only.
  - *MATLAB behaviour kept:* `tooslow` is never cleared, so after a round "improving too slowly" the next ones make one iteration
    each and the exit flag is 1 with "The function converged to a solution x."; after an expansion the point 1 per cent beyond replaces
    it even when worse (read in the source, no dedicated case); the limit on the evaluations is tested by equality and can be jumped
    over, after which the search stops without another round.
  - *Ends decided by rounding* (`osr`): where the optimum of the rule is at infinity the ends differ (parameters by up to 77 %, the
    objective by 1e-11 or less): measured-noise criterion for 7 cases listed by cause (six with the optimum at infinity, one that starts
    from a csminwel result); for most of them the bound exceeds the parameters, so the tests that count there are the replays and the
    short `*_iter` cases. `@test_broken`: `start_zero` and `union` (zero parameters at the start make the criterion's nudge a jump, so
    it doesn't apply; parameters off by 6e-2 and 9e-3; `start_zero_iter` and `union_no_zero` test the same models at the plain rule),
    and the Hessian of `sw_all_iter`, 40 iterations into the search and far from the mode (one entry at 4.1e-6 for the 1e-6 of
    `test/parity/hessian`).
  - *Display:* after a restart MATLAB prints the number of evaluations with the last digits of the longer number before it; Dynare.jl
    prints the number. `estimation` prints the iterations only with `verbosity` in `optim`, as with 4 and 5.
  - The search is serial (the Hessian afterwards is parallel); not timed.
  - Manual against code: `MaxIter` is 10000, not 5000, and holds for each of the three rounds (`MaxIter = 7` makes 18 iterations), as do
    `MaxFunEvals` and `MaxFunEvalFactor`; `verbosity` defaults to 2, not 1 (any value but 0 prints); `InitialSimplexSize` is a fraction
    (.05 is 5 per cent), not a percentage.

- **`ramsey_constraints` and the LMMCP solver** (2026-12-27; agent's port, inspected by the lead: the MATLAB script rerun by the lead
  gives the committed fixtures; `test/parity/ramsey_constraints`, 84 cases, largest path gap 2.5e-13):
  - ***Dynare's sign (a fault of the preprocessor or of the manual, reproduced).*** The complementarity condition is right only when the
    objective is a loss, as in Dynare's `test1.mod`. The manual speaks of a policy that maximizes the objective and doesn't mention
    this. With a utility, MATLAB fails when the bound matters (`nk_max`, `growth_max*`), or, with two bounds, **succeeds with the wrong
    one**: `nk_max_two` has the interest rate at its upper bound in periods 1 to 5, where the same model with minus the utility
    (`nk_two`) has it at the lower one in periods 1 to 4. Dynare.jl gives MATLAB's results in all of them. A candidate for a report.
  - *LMMCP ported instead of relying on PATH* (matlab/lmmcp/lmmcp.m, "unlimited permission" licence, header kept): the iterations are
    MATLAB's, no limit of 300 unknowns, no dependency. `lmmcp`, and `stack_solve_algo=7` with `solve_algo=10`, run it;
    `solve_algo=11` is PATH and needs PATHSolver (within 2.6e-12 of LMMCP on the new test, run once in a scratch environment).
    `extended_path(lmmcp)` at order 0 runs LMMCP too.
  - `oo_.deterministic_simulation.error` can be large after a success (`zlb_equation` 0.86, `nk_max_two` 0.24): LMMCP stops about 1e-8
    from the bound, MATLAB forgives a residual only within `eps`. With several bounded variables MATLAB's wrongly indexed second masking
    (pydynare #230) hides such residuals (`zlb_both`: 8.8e-9 instead of 0.86). Reproduced.
  - **A second `perfect_foresight_solver` on the same setup** starts from the state that the first left (changed 2026-12-27, as
    MATLAB's `oo_.endo_simul`; before, it started from the setup again; `nk_newton_first`, `nk_twice`, `nk_max_twice`). After a failure
    that state is the partial simulation: the second call then reports success for a part of the shocks (`nk_max_twice`: 66 %), as
    MATLAB.
  - `tolf`, `tolx`, `maxit` have no effect with `lmmcp` (MATLAB passes them to no one). Reproduced.
  - *An older check changed its solver, not its assertion* (`test/runtests.jl`, `test/models/irreversible/irbc2a.mod`): it asserts that
    investment is exactly 0 in the periods of the irreversibility constraint. That held because `lmmcp` was PATH; MATLAB's LMMCP
    stops within 1e-8 of the bound (-7.5e-9 at most there, and Dynare.jl's path is MATLAB Dynare 7.2's to 1e-15: the lead's MATLAB
    run on the stock files, not a fixture). The assertion now runs on the same model with PATH asked for (`irbc2a_path.mod`,
    `stack_solve_algo=7, solve_algo=11`), where it holds; `irbc2a.mod` itself must still solve.
  - `lmmcp` stays on for later simulations (`options_.lmmcp.status`). Reproduced (not for `extended_path`). The other solver options
    that persist in MATLAB (`stack_solve_algo`, `solve_algo`, `maxit`, ...) still don't in Dynare.jl.
  - The lines `options_.stack_solve_algo = 7; options_.solve_algo = 10;` of a `.mod` file (Dynare's `test1.mod` has them) are read for
    the perfect foresight solver; in MATLAB the second also changes a later `steady`, which is an error in Dynare.jl unless the
    command has its own `solve_algo`.
  - A bound that isn't a real number: MATLAB reports a failed simulation, Dynare.jl raises an error. A NaN bound is ignored by both;
    Dynare.jl warns. A bound infeasible for the terminal steady state: `steady` ignores bounds in both.
  - Complex values on the way: MATLAB's LMMCP computes with them, Dynare.jl's sees NaN and fails that homotopy step. After a failed
    simulation `error` can therefore differ: `growth_max`, `growth_max_c` (`@test_broken`); `zlb_empty` (2^-25 against 5 * 2^-28, not
    traced; not compared).
  - `lmmcp` with `linear_approximation`, or on a `model(linear)`: MATLAB stops ("Unrecognized field name "lb""); Dynare.jl: an error
    for the first, solves the second.
  - A model without lags (`forward.mod`, Dynare's own `lmmcp` test) can't be built by Dynare.jl, whatever the command
    (`assemble_lead_lag_incidence_2` is not defined): `@test_broken`, not from this change. [Fixed 2026-12-28: `forward` is an ordinary case, see "Models without lags or leads".]
  - `steady(solve_algo=10)` stays an error (`lmmcp` could now serve it, `evaluate_steady_state.m:282`).
  - *Steady state, unrelated to the bounds:* `zlb.mod` with `planner_discount=0.98` and no `initval`: `steady` differs from MATLAB by
    4.6e-9 relative (both within the solver's tolerance; not traced). The cases with a discount factor start at the steady state.
  - MATLAB's `condest` is an estimate; Dynare.jl computes the 1-norm condition number. It only decides a switch at 1e25, below 100
    unknowns.
  - Not covered: the other pydynare `cx_ramsey_constraints*` files one by one (complex bounds or parameters, which Dynare.jl
    refuses); `resid`'s header for complementarity conditions; the old `scenario!` interface and `src/global/sparsegrids.jl` keep
    their own complementarity code with PATH (the former's `permutationsR`, by reading, undoes itself when two conditions exchange
    equations; not run).
  - Manual against code: the manual gives the form "variable, operator, constant" only; the code also takes a parameter expression,
    `>=`, `<=`, the bound on the left and two bounds (`0 < i < 2.5`). Two lines for one variable are an error.
- **`g04`, Stock_SIR_2020: Newton through NaN** (2026-12-27, `test/parity/perfect_foresight`, `@test_broken`). The first command,
  `perfect_foresight_solver(tolf=1e-8)` without bounds, overflows in MATLAB (residuals 7.6e10, 1.5e85, Inf, NaN from iteration 10 to
  20) and recovers. Dynare.jl's residuals are the same up to iteration 10 (measured); at 11 its LU fails on the NaN in the Jacobian,
  the step is 0, and the solve fails; `lmmcp` then fails from that point. Not a matter of LMMCP (hidden until now by PATH's licence
  error).
  That is on arm64. On x86_64 (Mac Pro, Julia 1.13 and 1.10) the solve goes through and the simulation succeeds as MATLAB's, with
  its status and counts, but the path is 3.6e-4 from MATLAB's, above the 3e-4 of its class: `@test_broken` there on the path only.

- **Models without lags or leads** (2026-12-28; agent's work, inspected by the lead: the MATLAB script rerun by the lead gives the committed fixtures but for two cases of MATLAB's `k_order` MEX, which move by 8e-15 from run to run; `test/parity/no_lags`, 138 cases, 1050 checks pass and 1 is broken with the pinned preprocessor, 1048 and 1 with the 7.2 build, M4): purely forward and static models are built and run through `steady`, `check`, `stoch_simul`, `forecast`, `calib_smoother`, `estimation` (likelihood), `perfect_foresight_solver`, `simul`, the solver with expectation errors, `ramsey_model`, `ramsey_policy`, `discretionary_policy` and `osr`, within 1e-9 of MATLAB.
  - Errors as MATLAB: order 2 and above without lags (static models too, whose message says "purely forward") or without leads, unless the Hessian is structurally zero; `varexo_det`; `osr` without leads; `linear_approximation` and `endogenous_terminal_period`; `extended_path` without lags (in MATLAB the preprocessor stops).
  - *Faults of Dynare 7.2, not reproduced:* `forecast` after `stoch_simul` stops on an empty matrix when there is no state variable; `stoch_simul(periods = N)` without lags keeps `N - 1` periods (`simult.m` removes an initial value that `simult_.m` didn't return); `solve_algo = 12` on a purely forward model with a block to evaluate forward stops ("Too many output arguments", `sim1_purely_forward.m`; 14 takes the same branch, not run); without leads, `perfect_foresight_with_expectation_errors_solver` sets `oo_.steady_state` to the last period of the simulation.
  - *Broken, 1 check:* `solve_algo = 12` (and 14, not run) solves period-by-period models block by block in MATLAB, as a whole in Dynare.jl: the paths differ within the solver's tolerance (2.6e-6 on a static model with `tolf = 1e-5`; below 1e-9 with `tolf = 1e-13`).
  - `blanchard_kahn_rcond` (`src/estimation/newrat.jl`) read the wrong columns of the Jacobian without lags, so the likelihood of a purely forward model with a root of 1 and `lik_init = 1` stopped where MATLAB has a value: fixed with this test (`fwd_unit_est`, 1e-14 relative).
  - *Unsupported, an error:* `extended_path` of a purely backward model.
  - Purely backward models: an explosive root is now an error, as in MATLAB.
  - *Cause:* `Model()` called two functions that were never written (`assemble_lead_lag_incidence_2`, `_0`) for purely forward and
    static models; the way round it that `discretionary_policy` had now serves every model without lags. Two faults behind it,
    both fixed: the compressed Jacobian and `check` took row `i` of the lead-lag incidence for block `i` of the Jacobian (without
    lags row 1 is the current period), and LinearRationalExpectations returns zero responses to the shocks for a static model.
  - *In Dynare.jl for now, to move to the LinearRationalExpectations fork:* models without leads use `backward_first_order!`
    (`src/perturbations.jl`), a port of the "backward models" branch of `stochastic_solvers.m`, because the package's backward
    branch has no eigenvalues and no stability test, its static branch leaves `g1_2` at zero, and its generalized-Schur workspace
    can't be built for a static model.
  - *`linear_approximation` (any model):* Dynare.jl added the residual of the steady state to the linear system, MATLAB doesn't
    (`linear_perfect_foresight_problem.m`). Gap 5.2e-6 on the mixed model before, below 1e-9 now.
  - *Static models under perfect foresight:* each period starts from the solution of the period before and a failed period doesn't
    stop the others, as `sim1_purely_static.m`.
  - Not tried on models without lags: OccBin, an MCMC and the optimizers, `conditional_forecast`, `shock_decomposition`. The global
    methods (`src/global/`) and the old GMRES code read row 3 of the lead-lag incidence and will fail without a clear error.

- **Draft reports of the faults of Dynare 7.2 found in optimal policy and the optimizers** (2026-12-28, the user's request;
  `upstream-reports/dynare-7.2/5_...` to `14_...`, drafted by an agent and read by the lead; none posted). All ten faults, and the two
  small ones folded into reports 5 and 10, were confirmed again on the stock files with a minimal reproducer each. Fixes tested on the
  reproducers only for 5 to 10, 12 and 14; none for 11 (the sign is set in the preprocessor) and 13 (a choice). Two are in pydynare's
  list and credited (#324, #90). Corrections to earlier notes of this file: the wrong initial shock (report 6) concerns the approximated
  welfare after `stoch_simul` with deterministic shocks (`get_initial_state`), not the perfect foresight branch; the missing `phi` of
  the installed `nk_ramsey_osr.mod` is in its `steady_state_model` block; for report 8 the order must be set to 1 for discretion (leaving
  discretion out of the test of line 148 alone fails on `ghs2`). Dynare's `master` and its issue tracker were not read for these ten.

- **SolvOpt** (`solvopt.m`, `mode_compute = 101`, `opt_algo = 101`; 2026-12-28; agent's port, inspected by the lead: the MATLAB scripts rerun by the lead give the committed fixtures and noise measurements; `test/parity/solvopt`, 8066 checks pass and 1 is broken with the pinned preprocessor, 9614 and 2 with the 7.2 build, M4). Ported from solvopt.m, apprgrdn.m and the
  case 101 of dynare_minimize_objective.m. Left out, not reachable from Dynare: constraints, maximization, a step size given by the user
  (the exact gradient: next entry).
  - *With MATLAB's values* the port asks for MATLAB's points: 57 analytic cases (largest gap 6.1e-15), 23 searches of `osr` with
    4924 evaluations (6.9e-15) and 6 of `estimation` with 3107 (9.1e-16), with equal counts, exit flags and messages.
  - *On its own values every search is ill conditioned*, by one cause: `apprgrdn.m` raises the steps of the gradient to 2e-10, so the rounding
    error of a value of 1000 (1e-13) moves the gradient by 5e-4. MATLAB's own searches move under a nudge of 1e-13: after 4
    iterations on Smets and Wouters its log posterior moves by 0.1 (`est_noise.csv`; Dynare.jl's is 2e-3 from it). The ends go through the measured-noise criterion (all the searches that make a
    step are listed); `@test_broken`: the end of `planner_costpush` (the optimum of the rule is at infinity; MATLAB's own `phi_y` moves from 269 to
    5e10, Dynare.jl's is 3e12 on the M4) and 2 of the 1296 entries of the Hessian of `sw_all_iter`, 10 iterations into a search on 36 parameters. In `estimation`, `optim = ('LBGradientStep', 1e-6)` makes the search shorter (189 evaluations for 925
    on 4 parameters) with the same mode at 3e-8 in the log posterior.
  - *MATLAB fault (pydynare #975, confirmed):* with one parameter solvopt.m prints "Argument X has to be a row or column vector of dimension > 1."
    and returns without its results; MATLAB stops with 'Output argument "f" (and possibly others) not assigned'. Dynare.jl raises SolvOpt's message.
  - *MATLAB behaviour kept:* the last point is returned, not the best; a point without a value next to the end of a line search ends the search
    (exit flag -4); in `osr`, a start without solution makes no step (the gradient of the penalty 1e8 is zero, exit flag -4), and the
    `stoch_simul` at the end stops.
  - Manual against code: `LBGradientStep` is "Lower bound for the step size"; it is the relative step itself, and steps below 2e-10 become
    2e-10, so that values below 2e-10 divided by the parameter change nothing. `verbosity` 0 isn't silent: the warnings are printed
    (-1 is silent; only `silent_optimizer` sets it).
- **SolvOpt with an analytic gradient** (`osr(opt_algo = 101, analytic_derivation)`, `estimation(mode_compute = 101, analytic_derivation)`, GMM with `mode_compute = 101, analytic_jacobian`;
  2026-12-29; agent's port; `test/parity/solvopt_gradient`). Ported from the branches `app = 0` of solvopt.m; dynare_minimize_objective.m gives the gradient through
  analytic_gradient_wrapper.m in all three commands.
  - *With MATLAB's values and gradients* the port asks for MATLAB's points, a value where solvopt.m asks for a value and a gradient where it asks for a gradient: 55 analytic cases, 14
    searches of `osr` (1228 evaluations), 6 of `estimation` (522) and 8 of GMM (1316), largest gap of the commands' points 7.1e-15, of the analytic cases 2.1e-14, with equal counts, exit
    flags and messages.
  - *At MATLAB's points* the objectives agree to 3e-12 (relative to max(1, |value|)), the gradients of `osr` to 7e-13, of Smets and Wouters to 1.5e-9 (7e-8 where MATLAB takes finite
    differences), of GMM to 3e-11 of their terms.
  - *The searches themselves are now well conditioned until they converge*: 5 iterations on the 36 parameters of Smets and Wouters end at MATLAB's point to 4e-13 (with numerical gradients
    2.5e-5 after 10). Complete searches: the value and the exit flag plain, the point and the counts with the measured noise (MATLAB's own move up to 7e-7).
  - *Known discrepancies*:
    - `osr` with `analytic_derivation_mode = -2`: MATLAB stops, 'Unrecognized field name "param_vals"' (objective.m passes `[]` for `estim_params_`), although the manual gives `osr` this
      mode; Dynare.jl runs.
    - `osr`, infinite variance with the option: MATLAB's code is 175 (NaN), Dynare.jl's 174 (Inf); the value 1e8 is the same and the code is shown nowhere.
    - NKM, a complete search in mode -2: MATLAB stops in fjaco.m, because the wrapper takes the derivatives at every point of the line search; Dynare.jl only where a gradient is asked for,
      and goes on.
    - One parameter: as without a gradient (pydynare #975).
  - *Manual against code*: the list of optimizers with an analytic gradient in `estimation` (1, 3, 4, 5, 101) is what the code does; `osr(analytic_derivation_mode = -2)` above.
  - *Tests*: by the agent's runs on the Mac Pro (Julia 1.13.2), each with and without `--check-bounds=yes`, pinned preprocessor and 7.2 build: `solvopt_gradient` 4005 and 4162 pass;
    `analytic_derivation` 489; `mom_analytic` 636; `osr` 9626 and 1 broken, 13926 and 1 broken; `solvopt` 8066 and 1 broken, 9614 and 2 broken (the marks that were there).
  - *Not done, not checked*: arm64 and Julia 1.10 not run; GMM at orders 2 and 3 with 101 not tested by this task; the user-function documentation (`docs/`) has no entry for
    `analytic_derivation`; no benchmark.
- **Simulated annealing** (`simulated_annealing.m`, `mode_compute = 2`, `opt_algo = 2`; 2026-12-28; the same delivery and inspection; `test/parity/simulated_annealing`, 3254 checks pass with the pinned preprocessor and 3600 with the 7.2 build, M4). Ported from
  simulated_annealing.m and the case 2 of dynare_minimize_objective.m.
  - *The draws are MATLAB's*, draw for draw (`rand(1,1)` only, `MatlabTwister`), also in the second search of a file and after `set_dynare_seed`:
    all 36 analytic cases and all 7 of `estimation` (Smets
    and Wouters with 4, 5 and 36 parameters, NKM with the piecewise Kalman filter) keep MATLAB's points to the last evaluation, 4801 in `sw_five`, and so do
    the `osr` cases but one: `bounds_all` parts at evaluation 3567 at the latest of 4801 (the comparison of two values equal up to rounding; the end 1.9e-7 from MATLAB's, whose
    own moves by 3.0e-7).
  - The stream (`matlab_uniform_stream!`) is one for the `osr` commands (csminwel's too) and the searches by simulated annealing of `estimation`. New: a
    `set_dynare_seed` with another seed starts it again, for csminwel in `osr` too (as MATLAB; before, `osr` ignored it). Not followed: draws of other
    commands in between, a second `set_dynare_seed` with the same seed, algorithms other than `mt19937ar`. csminwel in `estimation` keeps its own stream of seed 0.
  - *Ill conditioned, by cause:* the search goes on until the temperature is far below the rounding error of the value; a case is listed when
    MATLAB's last temperature is below `1e-9*max(1, |value|)`, not by name. The evaluations before that temperature keep the plain rule.
    One point of the likelihood itself (the standard deviation of `ea` at 0.022, minus log posterior 30457 for 993 at the mode) is 4.0e-8
    relative from MATLAB's: criterion at the points above 1e4, MATLAB's moves in `est_point_noise.csv`.
  - *MATLAB faults:* a start outside the bounds, or `initial_temperature` of 0 or less: a message, then 'Output argument "fopt" ... not assigned'
    (Dynare.jl raises the message). The warning for an unknown key of `optim` says `solveopt:` (pydynare #26, confirmed). With `verbosity` 2 or 3 the
    text of three lines is repeated for each parameter (`fprintf` with a vector); not reproduced.
  - *MATLAB behaviour kept:* `MaxIter` counts evaluations, and the last one isn't used; without `osr_params_bounds` the bounds are plus and minus
    `huge_number` (1e7).
  - `estimation` prints the search only with `verbosity` in `optim`, as with the other optimizers; `osr` by default, as MATLAB.
  - Manual against code: `verbosity` 0 isn't silent: the numbers of draws at the end and the message of `MaxIter` are printed (only `silent_optimizer` stops them).
    The defaults of the manual are the code's.
  - Not run with these two: an MCMC, the diffuse or inversion filter, `loglinear` (the code after the search is shared); simulated
    annealing with its default options in `estimation` (`optim` shortens the cases); SolvOpt to its end on 36 parameters (once in
    MATLAB: 20587 evaluations, 124 s; not a fixture). No timing against MATLAB.
- **`model_comparison`: `Bayes_Ratio` is the posterior odds ratio when the priors differ (code against manual; checked in MATLAB 7.2; not in
  pydynare's list).** (2026-12-28; agent's port, inspected by the lead: the MATLAB script rerun by the lead gives the committed text
  fixtures, and result files with the same contents; `test/parity/model_comparison`, 200 checks pass with both preprocessors, M4.) The manual: "Ratio of the marginal data density of the model relative to the one of the first declared model".
  model_comparison.m does that only with an empty `ModelPriors` (then it also gives `Posterior_Odds_Ratio`, which the manual doesn't list);
  otherwise it computes `exp(lmpd-lmpd(1))`, with the priors in it. The driver always passes priors (1 for a model without one), so
  a `.mod` file never reaches the first branch. Example: `cmp_a(0.3) cmp_b(0.3) cmp_compare(0.4)` gives 0.65597 for `cmp_compare`,
  0.49198 with equal priors. Dynare.jl follows the code; `model_comparison!(context, models)` without `priors` gives both rows.
- **A model with an extension (pydynare #761, confirmed in MATLAB) or a folder.** `'a.mod'`: MATLAB looks for `a/Outputa_results.mat`;
  `'sub/a'`: for `sub/a/Output/sub/a_results.mat` (not in pydynare's list): both stop. Dynare.jl reads the intended files.
- **`'sub/m'` in `m.mod`.** MATLAB compares names without their folders and takes the current model for `sub/m` without a word;
  Dynare.jl reads the results of `sub/m`.
- **A NaN density** makes every posterior probability NaN, in both; the Bayes ratios of the other models stay finite. A zero prior of the
  first model gives a Bayes ratio of NaN for it and Inf for the others, in both.
- `oo_.Model_Comparison` keeps the models of earlier commands of the file; Dynare.jl keeps the last command's results only.
- A missing density: MATLAB's message, no results, and the file goes on, in both. MATLAB prints "I cant't find", Dynare.jl "I can't find".
- The preprocessor (both binaries) rejects a model named twice.
- Manual: "comparison of models estimated with maximum likelihood is not supported": the message is reached with MATLAB's files only
  (Dynare.jl has no maximum likelihood estimation).
  - With both Dynare.jl's `.jls` and MATLAB's `_results.mat` present, Dynare.jl's is read, even if it has no density (MATLAB's message,
    then a line naming the file read). Not ported: the LaTeX table. Candidates for reports: the Bayes ratio with priors, the two file
    names, `sub/m`, the invalid JSON (#625).

- **BVAR (`bvar_density`, `bvar_irf`, `bvar_forecast`)** (2026-12-28; agent's port, inspected by the lead: the MATLAB script rerun by the lead gives the
  committed fixtures and draws; `test/parity/bvar`, 1328 checks against MATLAB, 13 statistical checks on Dynare.jl's own draws and 8 on the
  statements pass, 1 is broken, with both preprocessors, M4).
  Options: `datafile` (.csv, .mat), `first_obs`, `nobs`, `presample`, `prefilter`, `constant`/`noconstant`, all `bvar_prior_*`, `forecast`, `bvar_replic`,
  `conf_sig`. Errors: `xls_sheet`, `xls_range`, several values of `nobs`. The options stay from one command to the next as in MATLAB, also those
  of an earlier `estimation`, `calib_smoother` (data options) and `stoch_simul`, `osr`, `ramsey_policy`, `discretionary_policy` (`irf`). `options_.irf`,
  `options_.bvar.conf_sig`, `options_.loglinear`, ... lines are read if only BVAR commands follow them. Results: `Dynare.bvar_results(context)`;
  `<model>/bvar_irf/simulations.mat`, `<model>/bvar_forecast/simulations.mat` as MATLAB; graphs `BVAR_irf_<lags>_<scheme>_<k>`, `BVAR_forecast_<lags>`.

  Preprocessor: both binaries leave the number of lags and the identification scheme of the BVAR commands out of the JSON (see above).

  A file without a `model` block, such as Dynare's own `bvar_standalone.mod` and the example of the BVAR note: both binaries accept it, but Dynare.jl stops before any
  command, setting up a model without equations (`LinearRationalExpectations.Indices` takes a maximum over no variable; the models without lags, built since the same day, are another case). `@test_broken` in `test_bvar.jl`. Work-around: any `model` block.

  Known discrepancies, MATLAB's faults that Dynare.jl **reproduces** (none is in pydynare's list):
  - `bvar_irf`: irf.m puts the impact matrix P (`Sigma = P*P'`) in the lags and multiplies on the right by `Phi`, so the *rows* of P are propagated as
    the shocks; the shocks are its *columns*. The first period of `oo_.bvar.irf.<stat>.<variable>.<shock>` is right. After it, with `SquareRoot` (P symmetric),
    variable and shock are exchanged; with `Cholesky` the responses are to other impulses, and no transposition repairs them. Checked by simulating a small
    VAR (`irfcheck.jl` in my folder, not delivered): the recursion on `P'`, transposed, gives the true responses. **The user may prefer the right responses here**, as decided
    for the diffuse smoothers on 2026-12-25: a change of three lines, and the fixtures would then need a corrected MATLAB.
  - `bvar_forecast` draws `bvar_replic + 1` models (`while d <= bvar_replic`); the bounds and the no-shock median use the ranks of `bvar_replic`.
  - `bvar_forecast` with `prefilter` and data after the sample: the RMSE compares forecasts of demeaned variables with data that are not demeaned.

  MATLAB's faults that Dynare.jl **doesn't reproduce**:
  - density.m ignores the failure flag of `chol`. With a missing observation (the posterior is NaN) or an improper prior (`bvar_prior_lambda <= 0`, a
    constant, no training sample: the prior is NaN) it prints a finite marginal density that means nothing. Dynare.jl: an error for the first, `NaN` and a
    message for the second, whose posterior is right and compared.
  - `bvar_forecast(forecast = 1)`: `squeeze` makes `with_shocks.Mean` and `Median` the draws themselves, and `Var` (also of `no_shock`) zeros. Dynare.jl gives the statistics.
  - #763 (no `first_obs`): confirmed in MATLAB (`Nonfinite endpoints ... for colon operator`), for `bvar_density`. An error in both.
  - #1004, #1005: MATLAB draws under `nograph`, and doesn't save the figures of `bvar_irf` (the first seen for `bvar_irf`: under `nograph` a run with `options_.irf = 0` stopped in its plot; the rest read in the code); Dynare.jl obeys `nograph` and saves them.
  - the message on explosive draws in `bvar_forecast` says "percent" for a fraction; Dynare.jl prints the count.

  Manual and note against code: `bvar-a-la-sims.pdf` says `conf_sig` is 0.9 by default (code: 0.6) and `first_obs` 1 (code: none, MATLAB stops). The grammar accepts a
  range for `nobs`; MATLAB R2026a stops on it (`Colon operands must be real scalars`): there are no "several densities" as the brief expected. The brief's "variable list"
  doesn't exist in the grammar (the variables are those of `varobs`). `nobs` stays at the value of the first command, so a later larger `first_obs` stops
  (MATLAB and Dynare.jl).
  Data files: with several extensions for one name read_variables.m takes the first of m, mat, xls, xlsx, csv; Dynare.jl's loader stops.
  The number of lags and the identification scheme are read from MATLAB's driver, written by a second run of the preprocessor in MATLAB mode in a
  temporary folder with the `-D` and `-I` arguments of the first; a file whose arguments are not known and that tests whether a macro variable is
  defined is refused.
  Noticed on the way, not changed: indexing an AxisArrayTable with a vector of names returns the columns in the table's order, so `get_data!`
  (`src/data.jl`) ignores the order of `variables`; estimation and the smoother look the columns up by name and are not affected.

- **LaTeX output commands** (2026-12-28; agent's port, inspected by the lead: the MATLAB script rerun by the lead gives the committed
  `.tex` fixtures; `test/parity/latex`, 62 + 9 checks pass with both preprocessors, M4):
  - The text of every file equals MATLAB's, the date line of the prior table apart (six models: Smets and Wouters, NKM, with and
    without TeX names, priors with and without `prior_trunc`).
  - `write_latex_prior_table` with measurement errors and `varobs` declared after the command: MATLAB prints "varobs should be declared
    before" and writes nothing; Dynare.jl reads `varobs` before any statement and writes the table (read, not tested).
  - The MATLAB lines `options_.prior_interval = ...;` and `options_.prior_trunc = ...;` stay an error; the table uses 0.9 and the
    `prior_trunc` of the last `estimation` command.
  - Reproduced oddity of Dynare: with `prior_trunc != 0` the prior table has two notes, one naming an option `options_.trunc` that
    doesn't exist.
  - Not checked: `estimated_params` without priors (maximum likelihood; by reading Dynare.jl stops before the command, MATLAB prints "No
    prior distributions detected"); the cost of the two extra preprocessor runs.
  - Two mechanisms now run the preprocessor a second time in MATLAB mode (this one and `bvar_arguments`, `src/bvar.jl`): to merge.
- **Small commands: `rplot`, `dynatype`, `dynasave`, save and load of parameters, native MATLAB commands** (2026-12-28; agent's port,
  inspected by the lead: the MATLAB script rerun by the lead gives the committed fixtures; `test/parity/small_commands2`, 301 checks pass
  with both preprocessors, M4):
  - Native MATLAB commands of the manual, which Dynare.jl evaluated as Julia (`UndefVarError`): ported, `dynare_version`,
    `set_param_value`, `set_shock_stderr_value`; `set_dynare_threads` checks its arguments as MATLAB and ignores the number with a
    warning (no MEX files); an error naming the command for `prior`, `search`, `internals`, `dplot`, `print_bytecode_*`,
    `get_mean`, `get_irf`, `get_smooth`, `get_update`, `get_posterior_*`, `get_param_by_name`, `get_shock_stderr_by_name`,
    `set_shock_skew_value`, `set_*_locally`, `pac.*`, `var_expectation.*`, and, by choice, for `send_*_to_workspace` (globals in `Main`
    could overwrite the user's variables) and `clean_current_folder` (it deletes files).
  - `stoch_simul(periods = n)` with `n <= drop`: MATLAB simulates nothing and `dynatype`/`rplot` stop; Dynare.jl keeps its simulation
    (an existing difference) and they use it. pydynare #762 (`dynatype` after `stoch_simul`) happens only then.
  - `save_params_and_steady_state` after `stoch_simul` without a `steady` before: by reading, MATLAB keeps the `initval` values in
    `oo_.steady_state` while Dynare.jl has the computed steady state. Read in the code, not run.
  - Manual against code: `rplot` "plotted in levels": with `loglinear` the code plots logs (read, not run).
  - The agent reported that a preprocessor error under `dynare(..., "stoponerror")` returns no context without throwing. Checked by the
    lead (Mac Pro, Julia 1.13): a syntax error and a rejected option both throw an `ErrorException`. Not confirmed; the new test's
    extra check of the context is harmless.

- **`model_info` and `model_diagnostics`** (2026-12-28; agent's port, inspected by the lead: the MATLAB script rerun by the lead gives the
  committed fixtures; `test/parity/model_info`, 58 cases, 719 checks pass and 2 are broken with the pinned preprocessor, 697 and 2 with
  the 7.2 build, plus 4 + 7 checks, M4).
  - *The block decomposition* is in neither the JSON nor the Julia files; both binaries write the block bytecode
    (`<model>/model/bytecode/block/{static,dynamic}.cod`), which `read_block_bytecode` reads (checked on Dynare's test suite with the
    local 7.2 build: all 1415 files give the blocks that the same binary writes in `driver.m`). The blocks are those of the binary that
    ran. **The local 7.2 build differs from the stock binary for 332 of 802 models of the test suite** (type, content or order inside a
    block; the 59 noted on 2026-12-27 counted only what the preprocessor prints on this repository's files), 9 of them in the new
    folder, `sw2007` and `nkm` included: for those MATLAB's blocks are compared with the pinned binary only. Not checked: whether the
    x86_64 pinned binary gives the same blocks.
  - `model(block)` can't be known from the Julia output: the command always checks the whole Jacobian;
    `model_diagnostics!(context; block = true)` does MATLAB's check by blocks.
  Known discrepancies (all in MATLAB's text; Dynare.jl prints the right name where MATLAB prints a wrong one or stops):
  - `subst_auxvar.m` (`model_info`): (a) type 3, the auxiliary variable of the first lag of a shock is shown one lag too far (`e(-1)` in the model: `e(-2)`);
    (b) type 8 without `orig_index` (`diff(log(y))`): `diff(`; (c) type 9 (lag of a `diff`): `orig_index`, the number of a variable, is used as a position in
    `M_.aux_vars`: characters that are no name, or "Index exceeds the number of array elements"; (d) type 11, from reading only (no test model has it: the preprocessor
    turned `diff(y(+1))` and `diff(y(+2))` into leads of `y`): the same, and the undefined variable `lags`. Kept as MATLAB: type 8 is shown without its lag (`diff(y)` for `diff(y(-1))`).
  - `model_info.m`: stops ("Unrecognized field name "orig_expr"") for a Ramsey model none of whose auxiliary variables has an original expression; stops ("Index
    exceeds...") in `block_dynamic` when the only lead is inside `steady_state()`.
  - `display_problematic_vars_Jacobian.m`: before a shock it prints the `lag of`/`lead of` of the line before, or stops ("Unrecognized function or variable
    'type_string'") when there is none; the auxiliary variable of a lagged shock gets the name of the endogenous variable with the shock's number, that of a lead
    an incomplete line; in the dynamic model the equation of a multiplier is printed with `%s` (from reading only: no test).
  - `evaluate_steady_state.m` in debug mode (which `model_diagnostics` sets): reproduced for the numerical solver (number of blocks, return code of `trust_region.m`, Inf/NaN
    in the start values), not for `ramsey_model`, nor for `model(linear)`, which MATLAB solves directly (the JSON doesn't tell). For solve_algo 1, 2, 6, 7, 8, 12 the
    line says that the solver failed, without a code.

  Manual against code: none found for the two commands (`incidence` alone is an error in the code, as the survey said).
  pydynare's `DYNARE_BUGS.md` has no entry on `model_info` or `model_diagnostics`: the faults above were found here, each but (d) and the `%s` in a MATLAB run.
  Found on the way, not changed:
  - `steady` on `example2_block_model_diag.mod` (Dynare's test, `rho = 1`): the static equations of `a` and `b` are `0 = 0`. MATLAB's `dynare_solve.m` passes over a
    non-square block that holds at the start; Dynare.jl's `block_solve!` gives up the decomposition when the pattern is structurally singular, solves the whole model and
    fails (`example2_suite`, `@test_broken`).
  - `ramsey_inst_equal` (`@test_broken`: the steady state only): the start values are the solution, and the function that `csolve` solves is 1e-17 for every value of
    the instrument. MATLAB stays at the start; Dynare.jl moves `c` by 3e-6 (within `solve_tolf`). With `steady(tolf=1e-11)` MATLAB succeeds and Dynare.jl raises error 81.

- **`heteroskedastic_shocks` and `heteroskedastic_filter`** (2026-12-28; agent's port, inspected by the lead: the MATLAB script rerun by
  the lead gives the committed fixtures; `test/parity/heteroskedastic`, 1222 checks pass with the pinned preprocessor and 1300 with the
  7.2 build, M4; fifteen existing likelihood, smoother and OccBin test files keep their counts).
  - *The ordinary likelihood is unchanged:* the three bit scripts print the same files before and after (7929, 12231 and 11887 lines)
    and one evaluation of the NKM objective takes the same time (`benchmark/RESULTS.md`, 2026-12-28).
  - *With OccBin:* MATLAB 7.2 supports the option with the piecewise Kalman filter and its smoother: ported, tested on NKM (also with
    `smoother_redux`, `lik_init = 2` and a unit root with diffuse periods). Its inversion filter ignores the block without a message;
    Dynare.jl does the same and prints a line.
  - *In Dynare.jl for now, to move to the KalmanFilterTools fork:* the package's two main smoothers take a period-dependent `Q`; its
    `kalman_likelihood`, `univariate_kalman_likelihood`, the two diffuse likelihoods and `univariate_kalman_smoother` take a matrix
    only. The multivariate likelihood calls the kernel once per run of periods with the same matrix; the other four are ported from
    the MATLAB files in `heteroskedastic.jl` (about 300 lines that largely repeat the package's filters).
  - *Ill conditioned, measured-noise criterion:* the smoother at Smets and Wouters' calibration (`cs_sw`, `sd_sw`: capital is 1.5e-8
    from MATLAB's, whose own value moves by 4.7e-8 under the nudge of 1e-13, measured by the committed script) and the PKF with
    `lik_init = 2` (the cause already listed in `test/parity/occbin_filter_options`).
  - A check of `test/parity/occbin_nkm/test_occbin_smoother.jl` asserted that the option is "not supported yet": removed with the port.
  Known discrepancies, faults of Dynare 7.2 (seen in MATLAB, the fixtures hold them):
  - **`smoother_redux` with the option gives wrong updated variables and state uncertainty.**
    `missing_DiffuseKalmanSmootherH1_Z.m` computes the updated shocks with `QRt = Q(:,:,1)*R'` and the variance of `[alpha; eta]`
    with `Q(:,:,1)` in every period. SW2007 (runs `sw_redux`, `sw_noredux`): the updated `k` is off by 2.8e-3, its uncertainty by
    1.4e-4; the smoothed variables agree. Dynare.jl takes the matrix of the period and agrees with MATLAB's run without
    `smoother_redux`. The univariate smoother (H3_Z) has the right updated shocks, the same fault in the uncertainty (read, not run).
  - **Correlated measurement errors stop the smoother** when it switches from the multivariate to the univariate diffuse
    smoother (pydynare 470; run `tr_mecorr_ka3`): `compute_Pinf_Pstar` gets the three-dimensional `Q`. Dynare.jl uses the
    shocks' own matrix and gives MATLAB's results of `kalman_algo = 4`.
  - Kept as MATLAB: the variance of a forecast k periods ahead uses the matrix of t + 1 at each step, not those of t + 2, ...;
    the decomposition of the filtered variables divides by the variance of the period after the sample; the forecast option
    uses `Sigma_e`.

  The first period (as MATLAB): the initial variance is that of `Sigma_e`. The linear filters start at the prediction for
  period 1, so a value for the first period of the sample doesn't enter the likelihood (only the smoothed shock of period 1);
  the PKF, and the diffuse smoother, make the step from period 0 to 1 and use it.

  Manual against code:
  - periods as integers may be one past the sample (`nobs + first_obs`): it changes the variance of the last prediction; dates
    may not (`<= dataset_.dates(end)`).
  - "Period indices can only be specified as dates if the dataset [has dates]": with undated data the code gives the rows the
    dates 1Y, 2Y, ..., so annual dates are accepted and match nothing, without a message (`ts_het_undated`). Dynare.jl: the same,
    with a warning.
  - "There can be only one scales and values directive each for a given shock": per block; several blocks add up.
  - The example of the OccBin section sets the inversion filter "while also accounting for heteroskedastic_shocks", which the
    paragraph above it rightly denies.
  - Not done: a parity test of `loglinear` with the block (Dynare.jl's `loglinear` refuses the test-suite model: an auxiliary variable
    for a lagged shock); `lik_init = 4` only against MATLAB's fallback to 1 (this Mac's MATLAB has no Riccati solver); an MCMC with the
    posterior smoother and `conditional_forecast` after the estimation ran to the end without a comparison;
    `realtime_shock_decomposition` and `initial_condition_decomposition` were not tried with the option.
  - Noticed on the way, not changed: Dynare.jl's CSV reader doesn't parse Dynare's own dates (`1901Y`, `1950Q1`), only `1901` and
    `1950-Q1` (`src/data.jl`); the test rewrites the dates in its copy.

- **I0, derivatives of the first-order solution with respect to the parameters** (2026-12-28; `test/parity/params_derivs`). Ported from
matlab/+identification/get_perturbation_params_derivs.m, get_perturbation_params_derivs_numerical_objective.m, fjaco.m, sylvester3.m and sylvester3a.m
(Dynare 7.2) in `src/params_derivs.jl`, at order 1 without the second derivatives (`d2flag`). A kernel, no command yet. The four modes of
`analytic_derivation_mode`; fs2000, Smets and Wouters (36 parameters), the NKM without its constraint, correlated shocks, a unit root, purely forward and purely backward
models at 1e-9; `dghx` and `dghu` of the finite differences (mode -1) with the measured-noise criterion. Not supported (errors): order above 1, `loglinear`,
`varexo_det`, `ramsey_policy` and `discretionary_policy` (which MATLAB allows in mode -1), models where a variable has no current value. (Agent's port, inspected by the lead: the MATLAB script rerun by the lead gives the committed fixtures; 739 + 87 + 16 checks pass
  with both preprocessors, M4.)
  - *The self-check against finite differences on x86_64* (the lead's runs on the Mac Pro, 2026-12-28): for Smets and Wouters the test compares the analytic derivatives with
  Richardson-extrapolated finite differences of Dynare.jl's own solution, at the larger of 1e-9 and the distance of two extrapolations. Both are at the rounding floor of these
  finite differences (about 1e-13 over a step of 1e-4), so the comparison is decided by noise: on the M4 `dghx` is 3.7e-9 from them against an estimate of 4.0e-9; on the Mac Pro
  6.3e-9 against 5.2e-9 and `dOm` 1.72e-9 against 1.67e-9 under Julia 1.13, `dghx` 1.03e-8 against 9.3e-9 under Julia 1.10. `@test_broken` on x86_64 for these. The derivatives
  themselves are within 5e-12 of MATLAB's on the three set-ups (modes 0 and 1). A bound with a stated margin for the rounding of the reference would be the sound test; changing
  the criterion is a weakening of a test, so it waits for the user's yes.
  - *The model's own derivatives* come by default from forward differentiation of the generated functions (`source = :forward`, a small
    number type with a derivative, no dependency), not from the preprocessor's `*ParamsDerivs.jl` files (`source = :preprocessor`,
    supported): both binaries abort when they write those files for a model with `STEADY_STATE()` (the NKM is one), the pinned build
    writes them with zeros only unless a command needs them, and with temporary terms both write the dynamic file wrongly for Julia.
    The two sources agree with each other and with MATLAB at 1e-9. For the commands to come (`identification`,
    `analytic_derivation`): pass `params_derivs_order=0` to the preprocessor, which avoids the abort.
  - *Measured-noise criterion in one place:* `dghx` and `dghu` of the finite differences (mode -1), where the rounding of the QZ
    decomposition is divided by the distance of 2e-5 between the two points; MATLAB's own moves are in `noise.csv`.
  - `sylvester3` is ported (one Schur decomposition for all the parameters, with the refinement of `sylvester3a`); the sibling packages
    have no solver for these equations with several right-hand sides.
  - `params_derivs`, where MATLAB 7.2 fails: static models (`get_perturbation_params_derivs.m:216`), models with one endogenous variable (`legacy_dynamic_g1.m:29`, pydynare
    #868, confirmed in MATLAB), purely forward models in mode -1 (`:301`), modes -1 and -2 with `estim_params_ = []`, which `+osr/objective.m` passes (`:253`).
    Dynare.jl gives the derivatives.
  - A singular static Jacobian: MATLAB uses its Schur decomposition only when the division gives a NaN; Dynare.jl also for an infinite value or a reciprocal condition
    number below `eps()`. With a unit root and an empty `qz_criterium` (it becomes 1-1e-6 inside the routine) MATLAB's `dYss` is NaN.
  - Modes -1 and -2 with a numerically computed steady state are wrong in MATLAB, by up to 100 %, and reproduced: with steps of 1e-5 the solver accepts its
    starting point (tolerance 6e-6). They must not be used as a check of the analytic ones there.
  - Mode -1 keeps calibrated covariances constant when a correlation is estimated, modes 0, 1 and -2 the correlations: reproduced.
  - `sylvester3.m` (pydynare #101) confirmed in MATLAB: a residual of 0.3 with a 2 x 2 block at column n. Not reachable at order 1; not copied.
  - The header of get_perturbation_params_derivs.m says that `dg1` is in DR order; its columns are in the order of `lead_lag_incidence`.
  - The steady state of auxiliary variables after a numerical solution: MATLAB computes them from the other variables, Dynare.jl keeps the solver's values
    (8e-9 apart in fs2000 with an `initval` block). Seen here, not caused or changed by this step.
  - `DynamicParamsDerivs.jl` and `StaticParamsDerivs.jl`: the pinned build writes them for every model, with zeros only unless the file has a command that needs
    them; the 7.2 build only then, in another format (rows `(equation, column, parameter, value)`, columns of the sparse Jacobian). Both abort when they write them
    for a model with `STEADY_STATE()`; `params_derivs_order=0` avoids it. With temporary terms the dynamic file is wrong in both (`T` never computed; `T` not declared).
  - `occbin_constraints` is rejected beside `identification`.
  - Not done: orders 2 and 3 (the second derivatives, `d2flag`, came with E8); `ramsey_policy` and
    `discretionary_policy` (errors; MATLAB's identification runs them in mode -1). Candidates for reports: modes -1 and -2 with a
    numerical steady state; static, one-variable and purely forward models; `estim_params_ = []` from `+osr/objective.m`; `sylvester3`;
    the preprocessor's abort on `STEADY_STATE()` and its temporary terms in Julia's parameter-derivative files.

- **The slice sampler: where Dynare.jl departs from MATLAB** (2026-12-28).
  - *The rotated sampler's directions.* The signs of the eigenvectors that MATLAB's `eig` gives depend on its LAPACK library (on two covariance matrices
    the signs were those of LAPACK's `syev` in one and of `syevr` in the other). Dynare.jl makes the largest element of each positive, so that
    its draws don't depend on the machine; where MATLAB has the opposite sign the draws are others from the same distribution. With MATLAB's
    directions the draws are MATLAB's.
  - *An endless loop of MATLAB.* `slice_sampler.m` (the loops of lines 222 and 268): after 30 steps the end of the interval is put on the bound and,
    where the posterior is infinite, moved inside by `sqrt(eps)` up to 300 times. The loop on `L > XLB` then starts again from the moved end and, if the posterior
    there is above the slice, goes back to the bound, for ever. Dynare.jl ends the step at the moved end.
  - *`use_prior_draws` from a start without posterior.* MATLAB stops with "Unrecognized function or variable 'best_candidate'": the threshold is `-Inf`, so
    that no draw is tried. This is the use that the manual gives for the option. Dynare.jl takes the first draw from the prior with a posterior.
  - *`use_prior_draws` with `fast_likelihood_evaluation_for_rejection`* (read in the code, not run). MATLAB evaluates `theta`, the last draw, in the
    place of the candidate (line 146), so that it accepts candidates whatever their density. Dynare.jl evaluates the candidate.
  - *`fast_likelihood_evaluation_for_rejection`.* Dynare.jl accepts the option and evaluates the likelihood completely: the draws are the same (NKM
    with the piecewise Kalman filter, 12 draws). In MATLAB the option saved no time there (1446 s against 1369 s).
  - *Options that persist.* In MATLAB `posterior_sampling_method`, its options, `mode_compute = 0` and `cova_compute = 0` set by the slice sampler remain in
    `options_` for the next `estimation` command of the file (read in the code). In Dynare.jl only `prior_trunc` (1e-10) does, as for the other options.
  - *Inversion filter.* In MATLAB the filter's solver (`csolve.m`, line 99) draws `randn` from the stream of the chain when it is stuck, so that the
    sampler's numbers after it differ from Dynare.jl's, whose solver draws from Julia's default generator (149 extra numbers against 1238 of the sampler on NKM, two
    chains of 8 draws). With the sampler's numbers taken from MATLAB the draws are MATLAB's.
  - *Files.* `slice_iter_info_<chain>.jls` has the variables of MATLAB's `.mat` file. MATLAB saves a chain's draws after each draw
    (`save_tmp_file`); Dynare.jl after each draw up to 200 draws, then after 1% more.
- **MATLAB's multivariate Kalman filter at the starting points of the slice sampler on Smets and Wouters** (2026-12-28). At the prior mode and at two draws of the
  prior (log posteriors of -4281 to -12712) MATLAB's log posterior differs from Dynare.jl's by 2.3e-6 to 1.4e-4. It moves by 3.1e-6 to 2.5e-4 when
  the parameters change by 1e-13, and MATLAB's univariate filter (`kalman_algo = 2`) gives Dynare.jl's value to the digits shown (differences of
  3.4e-5, 2.31e-6 and -1.36e-4 from its own multivariate filter). Listed as ill conditioned in `test/parity/slice_sampler`.
- **The slice sampler: inspection and tests** (2026-12-28; agent's port, inspected by the lead: a complete rerun of the MATLAB scripts gives
  the committed fixtures, noise measurements and replays, and `.mat` files with the same contents; `info.csv` differs in the recorded run
  times only; `test/parity/slice_sampler`, 594 checks, and 23 on the convergence diagnostics, pass with both preprocessors, M4; the
  existing MCMC tests keep their counts).
  - With the slice sampler MATLAB computes the convergence diagnostics whatever the number of draws, and Brooks and Gelman's at every
    iteration below 2000 draws: `src/estimation/mcmc_diagnostics.jl` does the same now (`test_slice_diagnostics.jl`).
  - *The seeds of the chains* (a correction of "Random number streams: what the seed controls"): MATLAB gives chain `j` the seed of
    chain `j - 1` plus `j` (1, 3, 6, 10, ... from seed 0), not `seed + j`: `posterior_sampler_initialization.m` overwrites the seed at
    each chain. The slice sampler's chains have these seeds and MATLAB's uniform numbers.
  - Not tested: the smoother, IRFs and forecasts after a slice run; the marginal density of the two NKM cases with the PKF (9 kept draws
    for 9 parameters: NaN in MATLAB). MATLAB needs 23 minutes for 12 draws of NKM with the PKF.
  - Manual against code:
    - `initial_step_size`: the manual says "in the interval [0,1]"; the code rejects 0 and 1.
    - Without `slice_initialize_with_mode` the manual says that the chains start "from a random location in the prior space"; one chain starts at the prior mode.
    - `mode`: named in the manual (`mode_files`) and in the code, but a `.mod` file can't give it a matrix.
    - `dsmh`: the manual gives the defaults `N` = 20 and `K` = 50, `default_option_values.m` has 200 and 10.
    - The options `maximize`, `maximize_using_mh_bounds`, `mode_compute`, `draw_init_state_from_smoother` and `draw_init_state_with_rotated_slice` of the slice sampler are not in the manual.
    - A comment of `check_posterior_sampler_options.m` says that the slice sampler sets `mh_replic = 100`; it doesn't (20000).
  - Another fault, read in the code and not run: `set_mcmc_prior_bounds.m` builds its error message with `M_` and `estim_params_`, which
    it doesn't have. pydynare #365, #366 concern options that raise an error here; #989 is Octave only; #972, #974 are in code shared
    with the Metropolis-Hastings; none was run in MATLAB.

- **E4, the samplers `hssmc`, `dsmh` and `dime_mcmc`** (2026-12-29; agent's port; `test/parity/smc_samplers`, fixtures: MATLAB R2025b, Mac Pro, stock Dynare
  7.2, for `dime_mcmc` with the correction `corrected_dime.m`), in `src/estimation/smc_samplers.jl`, `hssmc.jl`, `dsmh.jl`, `dime.jl`.
  - *How*: the samplers' random numbers are drawn before each loop over the particles; the loop runs on as many tasks as Julia has threads, each with its own
    copy of the context, BLAS on one thread; the draws are identical with and without threads (tested). The command's own run uses a `Xoshiro` seeded from the
    default generator, as the other samplers; the draws of the prior of particle `j` use MATLAB's stream `seed + j` for the uniform priors, so with uniform
    priors only the initial particles are MATLAB's (tested). `mode_compute`, `mh_replic`, `mh_nblocks`, `mh_drop`, `load_mh_file`, `mh_recover`,
    `mh_tune_jscale`, `cova_compute` have no effect, as in MATLAB. No particle files are written (MATLAB: `<model>/hssmc/particles-i-n.mat`, ...): the results
    are in `Dynare.smc_sampler_results()`.
  - *Faults of Dynare 7.2* (checked in its code; "run": also seen in a MATLAB run of the folder; candidates for reports):
    - **DIME does not sample the posterior** (not in pydynare's list; decided on 2026-12-30: Dynare.jl includes the missing term). `dime.m` moves the chains in transformed coordinates (log, logit) but accepts with the posterior
      density of the original parameters, without the Jacobian of the transformation: its draws of a bounded parameter have the posterior density divided by the derivative of the parameter with respect to the transformed one.
      Dynare.jl has the Jacobian in the acceptance ratio and in the weights of the global proposal, and stores the posterior kernel of the parameters. The reference is `dime.m` with `corrected_dime.m`; Dynare.jl agrees with it
      draw for draw, and `stock_dime.csv` says what the stock file gives. On a posterior known exactly (10 runs, t tests with 9 degrees of freedom): the stock `dime.m` gives the Gamma the mean 2.0 (exact: 3; t = -74) and the Beta 0.27 (exact: 1/3; t = -44); the corrected one |t| <= 1.5 for the six moments, Dynare.jl |t| <= 3.2 (over 400 further runs of Dynare.jl |t| <= 2.1, mean of the Gamma 3.0016 with a standard error of 0.002). On the four-parameter Smets and Wouters against
      `dsmh`: `cprobp` 0.8991 (standard error 0.0010) with `dsmh`, 0.9066 (0.0003) with the stock `dime.m`, 0.9008 (0.0002) with the corrected one; `crpi` 1.318 (0.006), 1.273 (0.001) and 1.311 (0.001). Against `dsmh` the t statistics of the four parameters are -1.4, -4.6, 7.0 and -6.9 with the stock file, -0.6, -1.3, 1.6 and -1.0 with the correction, and 0.1, -1.5, 1.3 and -0.6 for five runs of Dynare.jl.
    - DIME starts the chains with the log likelihoods of the prior draws in the place of the posterior kernel (#370; run). `corrected_dime.m` corrects it too; it is not what biases the draws. Dynare.jl's command starts with the kernel.
    - `GetPosteriorMeanVariance.m` divides DIME's sums by the number of parameters (#371; run). Dynare.jl divides by the number of draws.
    - DIME: `nchain = 6` passes the check and stops in `randi` (run); `tune = niter` passes and stops with an index 0 (#371; run). Errors before the sampler in
      Dynare.jl. `tune` keeps `tune + 1` iterations (manual: `tune`); Dynare.jl too.
    - `hssmc.m`, when the last stage makes no resampling, resamples the particles at the end but not `tlogpostkernel` and `loglikelihood`, which it saves with
      them. In Dynare.jl they follow the particles.
    - `hssmc.m` and `dsmh.m` take the exponential of the increments of the log weights: below about -745 (or above 709) the weights are NaN. `hssmc` stops in
      `chol` (run: `overflow`), `dsmh` never ends (#364, not run); between -708 and -745 denormal numbers cost MATLAB digits (seen: 1e-8 in the particles).
      Dynare.jl takes out the largest increment first. `dsmh`'s search of the scale stops with an error after 500 values.
    - The smoother (or `filter_step_ahead`, `forecast`) with `sub_draws` equal to the number of draws, the default with at most 1200 particles, stops:
      `GetAllPosteriorDraws.m` evaluates `column>0 || ...` with `column = 'all'` (run: `all_particles`, `dsmh_smoother`; not in pydynare's list, Octave accepts
      it). Dynare.jl uses all the particles.
    - `dsmh` with `bayesian_irf` or `moments_varendo` stops: `pdraws` not assigned (#361; run). Dynare.jl runs them.
    - After an SMC sampler with `smoother`, the classical smoother at the posterior mean runs too and `store_smoother_results.m` erases the posterior smoother's
      results (run: `hs_post`). Dynare.jl keeps both.
    - The posterior statistics of a previous estimation are reported again (#372, read in the code, not run). Dynare.jl computes the new ones.
    - `trace_plot_dime.m` draws whatever `nograph` (#1001); Dynare.jl too, as for the MCMC diagnostics.
    - `smc_samplers_initialization.m` draws particle `j` with the seed `seed + j`: runs with the seeds 1, 2, 3, ... share nearly all their initial particles, so
      they are not independent (seen here: ten runs of `hssmc` with the seeds 1 to 10 were on average 20 log points of marginal density and 3 standard errors
      away from 40 independent runs of Dynare.jl; hence the seeds 1000, 2000, ... of `statistics.txt`). After the initialization it also puts the generator back
      where the last particle's draws started. Dynare.jl keeps `seed + j` only for the uniform priors, so with uniform priors its runs with neighbouring seeds
      share draws too.
    - `hssmc` with `steps = 1` gives the draws of the prior as the posterior, with a log marginal density of 0 (run). An error in Dynare.jl.
    - `dime_mcmc` can't run with the inversion filter: `dime.m` gives the objective a 13th argument that `IVF_posterior.m` doesn't have, "Too many input
      arguments" (run: `dime_ivf`). Dynare.jl runs it.
  - *Manual against code*: the manual says that `hssmc` and `dime_mcmc` don't support `moments_varendo`, `bayesian_irf` and `smoother`; the code runs them (run:
    `hs_post`; `dime_mcmc` read only). `N` and `K` of `dsmh`: already recorded.
  - *Not supported, with an error*: `mh_posterior_mode_estimation` with `dime_mcmc`. MATLAB's `options_.smc_posterior_mode_estimation` can't be set by the
    command.
  - *The piecewise Kalman filter in the tails*: at draws far in the tails of the wide priors of `NKM_common.inc` its log likelihood differs between MATLAB and
    Dynare.jl (rounding in both programs: "The OccBin PKF likelihood loses digits in the tails of wide priors"). The OccBin cases of the folder use narrower
    priors for this reason (`nkm_pkf.mod`), stated in the README; with them the gap is below 1e-12.
  - *Tests*: by the agent's runs on the Mac Pro (Julia 1.13.2), with the pinned preprocessor without options and with the 7.2 build with `--check-bounds=yes`
    (the two other combinations not run): `smc_samplers` 582 of 582, `mcmc` 88, `mcmc_options` 213, `slice_sampler` 591, its diagnostics 23. The whole MATLAB
    script, run into an empty folder, gives `.mat` files (after their 128-byte header) and `.csv` lines identical to those the tests used.
  - *Not done*: `dsmh` with the piecewise Kalman filter against MATLAB (one evaluation takes seconds in MATLAB and the case needed more than an hour; `ds_ivf`,
    the inversion filter, takes its place); order 2 (`hssmc` with `filter_algorithm = nlkf` ran once in Dynare.jl on the small model of `particle_filters`, not
    compared with MATLAB, no test); no timing against MATLAB; arm64 and Julia 1.10 not run; MATLAB's particle files, `hssmc_mode.mat` and `tex` output are not
    written.
- **The `data` command and `init2shocks`** (2026-12-28; agent's port, inspected by the lead: the MATLAB scripts rerun by the lead give the
  committed fixtures; `test/parity/data_command` 176 + 21 checks with the pinned preprocessor and 178 + 21 with the 7.2 build,
  `test/parity/init2shocks` 662 with both, M4; the log likelihood with `data` equals the run with the options bit for bit on Smets and
  Wouters and NKM).
  `plot_shock_decomposition`: move `init2shocks` from the options that raise an error to the supported ones; the values plotted (plain, groups,
  `diff`, `yoy`, `flip`, `init2shocks`) are now compared with MATLAB's in `test/parity/init2shocks`.

  `initial_condition_decomposition`, `realtime_shock_decomposition`, `shock_decomposition`: the data file, `first_obs`, `nobs` and `parameter_set`
  of an earlier decomposition command hold for the next ones, as MATLAB's `options_` (Dynare.jl took the estimation's sample and
  default parameters before: `initial_condition_decomposition` after `shock_decomposition(parameter_set=prior_mean, first_obs=5, nobs=60)`).

  Data files: dates in the first column of a CSV file are read as MATLAB writes them (`1901Y`, `1901A`, `1950S1`, `1950H1`, `1950Q1`, `1950M1`,
  `1950W1`, any case, `1950-01-31`), whatever the name of the column; rows that don't follow each other are numbered from the first date with a
  warning. A data file with dates can be used with the integer `first_obs` of `estimation` (it was an error).

  Known discrepancies (faults of Dynare 7.2, each run in MATLAB):
  - `data` with `last_obs` and `nobs`: makedataset.m stops with "Unrecognized function or variable 'lastobs'" (line 205). Dynare.jl uses them if they
    agree, else an error.
  - `realtime_shock_decomposition` after a `data` command: MATLAB smooths the whole sample for every vintage (makedataset.m doesn't read
    `options_.nobs`). Dynare.jl gives the vintages, equal to those of the run with the options.
  - `plot_shock_decomposition(init2shocks)`, when it has to compute the decomposition of the initial conditions, loses the record of the plotted
    variables (`out = oo_`), so `squeeze_shock_decomposition` without a list finds nothing. Dynare.jl keeps it.
  - MATLAB ignores `xls_sheet` and `xls_range` of `data` (Dynare.jl: an error).
  - pydynare's `DYNARE_BUGS.md` 312 (`init2shocks` in the decomposition of the initial conditions): can't be reached from a `.mod` file, the preprocessor
    takes `init2shocks` in `plot_shock_decomposition` only; not checked in MATLAB.

  Manual against code: the manual says `xls_sheet` and `xls_range` of `data` work as in `estimation`; the code never reads them. It doesn't say that
  `first_obs` and `nobs` of `estimation` are ignored after `data`, nor that `datafile` is then an error.
  Not done, not checked:
  - `estimation(datafile = <dated file>, first_obs = N > 1)` and `data` followed by `estimation(first_obs = N)`, both with trends: errors. MATLAB runs them;
    they need `likelihood_first_period` (`likelihood.jl`, not in my list) to know the row.
  - A `data` file `.m` that is a program (Dynare's `data_ca1.m`: `reshape`, `data(:,1)`) can't be read: an error. Lists of numbers can.
  - `conditional_forecast` after `data`: compared through equality with the run with the options, in MATLAB and in Dynare.jl (random draws).
  - `prefilter = 1` was dropped from `ls2003_plot.mod` (the decompositions don't support it), as were its epilogue, `type=aoa` and `detail_plot` parts.
  - `set_time` (which MATLAB combines with the dates of the data) is not in Dynare.jl.
  - After a `calib_smoother(first_obs = N)`, MATLAB keeps N for the trends of later commands also after a `data` command; Dynare.jl doesn't.

  - In MATLAB `plot_shock_decomposition(nograph)` also stops the graphs of the `plot_shock_decomposition` commands that follow (`options_.no_graph` persists,
    seen in a fixture run: the figure after it was missing); in Dynare.jl it holds for its command. Not changed.
  Also changed on the way: `get_data!` and `get_transposed_data!` given a table indexed undated rows by position and failed on dated
  ones; they now look rows up by label.

- **`perfect_foresight_controlled_paths`** (2026-12-28; agent's port, inspected by the lead: the MATLAB script rerun by the lead gives the
  committed fixtures; `test/parity/controlled_paths`, 109 cases (113 since the cases `dates_sum_*` below: 923 and 25, 1258 and 5), 865 checks pass and 25 are broken with the pinned preprocessor (which
  drops `learnt_in`, so the expectation-errors cases stop with a clear error there), 1200 and 5 with the 7.2 build, M4; paths within
  1e-14 of MATLAB's at the default `tolf`, with its iteration and homotopy counts).
  Known discrepancies (all checked in MATLAB, `info.csv` and `fixtures.csv`; cases in brackets):

  - **Homotopy with controlled paths loses the other shocks** (new, not in pydynare's list; `perfect_foresight_solver.m`, `homotopy_loop`):
    until a step has succeeded, `exo_simul(simperiods,:) = exobase(simperiods,:)` resets every exogenous variable, not only the free ones.
    If the first successful step is also the last (`homotopy_max_completion_share < 1` with the default `homotopy_initial_step_size`), the
    simulation, reported as a success, has none of the other shocks. [`rbc_homotopy_share`: a shock of 0.3 on `e_y` comes back as 0;
    with `homotopy_initial_step_size=0.25`, `rbc_homotopy_share_steps`, it is there.] Dynare's own tests `homotopy_linearization_condpaths` and
    `homotopy_marglinearization_condpaths` use it that way and check only the controlled periods. **Dynare.jl reproduces the numbers and
    prints a warning** (stock 7.2 is the target; a candidate for a report).
  - pydynare #160 [`nk_exclude_free*`]: confirmed (wrong name; index 0). Dynare.jl's error names the right variable.
  - pydynare #161 [`nk_linear_last`, `nk_linear_approximation_last`]: confirmed, an index error. Dynare.jl solves (= `stack_solve_algo=1`).
  - pydynare #162 [`ee_*learnt_shock_on_free`]: the swapped arguments are confirmed (unreadable message). `learnt_in =
    M_.learnt_shocks.learnt_in` with several blocks is not an error in MATLAB as in Octave [`ee_two_learnt_shocks` runs]. Dynare.jl gives
    the message in order.
  - pydynare #967 [`rbc_tolf_tiny`, `rbc_tight`]: confirmed, already at `tolf=1e-10`. Dynare.jl takes a zero step, as without controlled
    paths (`rbc_tight` is then solved by the homotopy).
  - New: one simulation period [`nk_one_simulation_period`], hence also the last informational period with a controlled path
    [`ee_last_period`]: index error in `controlled_paths_substitute_stacked_jacobian.m` (`p == 1` reads two periods). Dynare.jl solves.
  - New: a shock in period 0 with controlled paths [`nk_period_zero_shock`]: index error. Dynare.jl solves.
  - New: `sim1_linear.m` on a singular system [`nk_no_effect_linear`]: a success with a residual of 1.87 (`A\b` warns, the `catch` never
    runs). Dynare.jl: `status = false`. This holds without controlled paths too: `sim1_linear!` used to stop with a `SingularException`.
  - `model(linear)` with `stack_solve_algo=7` [`nk_linear_ssa7`]: MATLAB refuses; Dynare.jl solves (the JSON doesn't tell that the model is linear).
  - The terminal steady state with `steady_solve_algo=13` (MEX `block_trust_region`) from a far start: MATLAB finds it, Dynare.jl
    doesn't [`suite_homotopy_*`, `suite_ee_homotopy_*`, `@test_broken`]. Not a matter of controlled paths; same runs with the
    steady state in closed form agree [`growth_*`].

  Manual against code: the manual lists `stack_solve_algo` 0, 1, 2, 3, 6, 7 for the block; the code also accepts 8, 9 and 10
  (8 compared). The manual doesn't say that `lmmcp`, `constant_simulation_length`, `endogenous_terminal_period`, purely backward,
  forward and static models are refused.

  Preprocessor: the pinned build accepts `perfect_foresight_controlled_paths(learnt_in=...)` and drops `learnt_in` from the JSON
  without a word; 7.2 writes it (1 when absent). 7.2 refuses the option without the expectation-errors commands.
  - `extended_path` with the block: MATLAB refuses, and so does Dynare.jl now (it ignored the block silently).
  - Annual dates (`2001Y`) are read in `first_simulation_period`, `last_simulation_period`, `learnt_in` and the controlled paths; in a
    `shocks` block they still fail (`parse_dynare_date`, `src/initialization.jl`).
  - The older Julia interface `scenario!`: `scenario!(name, period, value, exogenous, infoperiod)` (`initialization.jl`, `conditional_simulation.jl`) is the older Julia interface to
    the same idea: the variable, the exogenous variable freed, the informational period. It goes through the former solver
    (`_perfect_foresight!`: no homotopy, no MATLAB status) and is untouched. `perfect_foresight_solver` raises an error when both are given.
    The keyword function `perfect_foresight!` doesn't read the block (nor did it read the other blocks' `learnt_in`); not changed.
  - Not done: the block with the expectation-errors `datafile` (coded, no case). (`shock_paths` with `exogenize`: done 2026-12-28, step P2.)

- **E8, `analytic_derivation` in `estimation` and `osr`** (2026-12-28; agent's port, inspected by the lead: fixtures regenerated identical, 21 files;
  `test/parity/analytic_derivation`, 488 checks with each preprocessor). Ported from matlab/estimation/dsge_likelihood.m, priordens.m,
  dynare_estimation_init.m, dynare_estimation_1.m, matlab/kalman/likelihood/kalman_filter.m, kalman_filter_ss.m, computeDLIK.m, their univariate counterparts,
  matlab/optimization/csminwel1.m, newrat.m, matlab/+osr/objective.m and the `d2flag` part of matlab/+identification/get_perturbation_params_derivs.m and
  hessian_sparse.m (Dynare 7.2) in `src/estimation/analytic_derivation.jl`, `kalman_derivatives.jl`, `src/params_derivs.jl`, `src/osr.jl`. At fixed points
  (fs2000, Smets and Wouters, the NKM without its constraint; with and without measurement errors, both filters, missing observations, `lik_init = 2`, `presample`)
  the value of the objective is within 1e-9 of MATLAB's, the gradient within 1e-7, the outer-product, asymptotic and full Hessians within 1e-6 of the scale of
  each entry (the rule of `test/parity/hessian`); MATLAB's seven searches by csminwel and newrat are replayed at 1e-9; `osr`: loss 1e-9, gradient 1e-7.
  - *The gradient alone* (csminwel, multivariate filter) comes from a pass back through the filter (reverse differentiation), which Dynare doesn't have: its cost
    doesn't grow with the number of parameters. MATLAB's recursions are kept for the Hessians, the scores of the periods and the univariate filter. Both are
    compared with MATLAB at every point.
  - *Second derivatives of the solution* (`params_derivs(...; second = true)`): exact in modes 0 and 1, the finite differences of hessian_sparse.m in mode -2; an
    error in mode -1.
  - *Correct where MATLAB is wrong* (each measured in MATLAB against finite differences of its own likelihood, `checks.txt`): calibrated covariances beside
    estimated standard deviations (MATLAB's derivative holds the correlation constant, its likelihood the covariance: 1% of the gradient in the example);
    `presample` longer than the convergence of the filter (MATLAB adds the rest of the presample to the gradient, not to the likelihood); `osr`, whose objective
    becomes the second moments about zero with the option (`Var(y) + E(y)E(y)'`), so that the optimum changes when a target variable has a steady state other
    than zero (`osr_level`; Dynare.jl keeps the objective, and the test checks that MATLAB's loss and gradient are Dynare.jl's plus these terms). Candidates for reports.
  - *An error where MATLAB is wrong*: `lik_init = 5` (the derivative of the initial variance is taken as zero: 31% of one gradient entry), and `lik_init = 4` for the
    same reason in the code (not seen: this Mac's MATLAB has no solver for it and falls back to `lik_init = 1`).
  - *MATLAB stops, Dynare.jl gives the result*: `osr(order=1, analytic_derivation)` with a plain `model;` (no `dynamic_g2.m`); `analytic_derivation_mode = -1` with
    estimated measurement errors (at a fixed point; with a mode search mode -1 is an error here, the Hessian after it needs second derivatives).
  - *MATLAB stops, Dynare.jl gives an error*: missing observations with the multivariate filter ("Brace indexing is not supported for variables of type double", `checks.txt`).
  - *A parameter without a value* (three in Smets and Wouters) makes MATLAB switch to `analytic_derivation_mode = -2` (finite differences), because `NaN - NaN`
    counts as a change by the steady state. Dynare.jl switches only when a value changes, and stays exact.
  - *Reproduced*: pydynare #18, csminwel takes the gradients after a "cliff" at the wrong point (csminwel1.m, lines 167, 200 and 254); the sign of
    dsge_likelihood.m's asymptotic Hessian.
  - *Not checked or not applicable*: pydynare #116 (not reachable from the likelihood), #117 (names in a message), #376, and #118, #119, #374, #375 (6.5 only).
  - *Manual against code*: the manual says that `analytic_derivation` works "without missing observations"; the univariate filter accepts them in the code, and
    gives the right derivatives. `analytic_derivation_mode` isn't in the grammar of `estimation` (a syntax error): Dynare.jl's option table accepts it from the
    function API. Dynare 7.2 has no `analytic_derivation = 2`: the Hessian is chosen by `options_.analytic_Hessian`.
  - *The preprocessor* (the lead's change, with this step): `dynare()` passes `params_derivs_order=0` unless the argument is given. With `analytic_derivation` or
    `identification` in the file both binaries otherwise write the derivatives of the model with respect to the parameters, which nothing in Dynare.jl reads
    (`params_derivs.jl` differentiates the model's functions), stop on a model with `STEADY_STATE()`, and Julia compiles the files for minutes.
  - *Tests changed by the lead*: the three checks of `test/parity/osr` that `osr` refuses the two options are gone (the options are now tested in the new folder; 9626
    and 13926 checks instead of 9629 and 13929).
  - *Kernels to move*: `src/estimation/kalman_derivatives.jl` (the recursions with derivatives) belongs in KalmanFilterTools, its Lyapunov solver with many
    right-hand sides in LinearRationalExpectations.
  - *Not done*: second derivatives in mode -1; `lik_init` 4 and 5; the
    maximum-likelihood parts of Dynare's test files (no estimation without priors here); where newrat is stopped after two iterations (NKM, Smets and Wouters) only
    the replay is tested.
- **E9 and E10, GMM and SMM (`matched_moments`, `method_of_moments(mom_method = GMM | SMM)`)** (2026-12-28; agent's port, inspected by the lead;
  `test/parity/gmm_smm`: 1548 checks and 1 broken with the pinned preprocessor, 1551 and 1 with the 7.2 build, on the M4). Ported from matlab/+mom/run.m,
  matched_moments_block.m, get_data_moments.m, objective_function.m (without the analytic derivatives), optimal_weighting_matrix.m, mode_compute_gmm_smm.m,
  standard_errors.m (finite differences), Jtest.m, transform_prior_to_laplace_prior.m, default_option_mom_values.m, print_info_on_estimation_settings.m,
  display_comparison_moments_irfs.m (Dynare 7.2) in `src/mom/` (`matched_moments.jl`, `moments_objective.jl`, `gmm_smm.jl`, `gmm_smm_display.jl`). The pruned
  state space at orders 2 and 3, the simulation, the filters and the optimizers are those of the other commands. Nine models (An and Schorfheide's, an RBC with
  measurement errors and missing data, Smets and Wouters with 9 parameters and 22 moments, the NKM without its constraint at order 2). The moments of the data,
  the weighting matrices, the bounds, and the objective with its error codes and model moments at 7 or 8 fixed points of each variant: 1e-9. At MATLAB's
  estimates: standard errors and covariance 1e-5, the J statistic and its p-value 1e-9. MATLAB's searches replayed stage by stage. SMM gets MATLAB's normal numbers
  from files. Results: `Dynare.method_of_moments_results()`, a `MomentsResults`.
  - *Fixtures from MATLAB with a correction of one line*, named in the file headers (`use_replaced_dynare72.m`): the cases at order 3 (`ansch_orders`, `ansch_smm`,
    `rbc_gmm`), because stock Dynare 7.2 stops at order 3 and with `k_order_solver` with `Unrecognized field name "verbosity"` (pydynare #884, confirmed; the copy of
    default_option_mom_values.m sets that field, which only decides what is printed); `rbc_me`, where `bounded_shock_support` cuts the lower tail of the measurement
    errors twice in stock run.m (#452, read in the code) and both tails in the copy, as Dynare.jl.
  - *The fixtures of the three order-3 cases are not reproducible to the bit* (the lead's rerun of the scripts, 2026-12-28): MATLAB's results at order 3 differ in
    the last bit between two runs (1e-16 in the moments and the objective), which becomes 4e-11 and 4e-10 in the standard errors and covariances (compared at
    1e-5), 3e-10 in the J statistic of `rbc_gmm` (compared at 1e-9: a thin margin) and 6e-8 in its optimal weighting matrix (not compared). The test passes
    with either set (1548 and 1 broken). All the other files of the folder came out identical.
  - *Listed as ill conditioned, by cause* (measured-noise criterion; `noise.csv`, `noise_replays.csv` by the folder's scripts): the replays of the searches by
    csminwel alone (`ansch_gmm`, `sw_gmm`, `nkm_gmm`; the updates of the inverse Hessian amplify rounding along a search: MATLAB's own replay moves by up to 1.5e-5
    when its start is nudged by 1e-13), and the ends of Dynare.jl's own five searches. On `sw_gmm` the check at the end asserts little (MATLAB's own end moves by 3.8
    around 47); the replay is the stronger check there. **Listed quantities that fail the criterion, by set-up** (`@test_broken` where they fail; measured 2026-12-28 on the
    M4 under Julia 1.12 and on the Mac Pro under Julia 1.10 and 1.13, each with and without `--check-bounds=yes`, the same with both preprocessors). The option
    matters because it changes the rounding (with bounds checking forced, the loops of Base's sums are not vectorised), and the three set-ups don't run with the
    same setting: `Pkg.test` forces bounds checking up to Julia 1.12 and no longer does in 1.13, so the Mac Pro's full suite under 1.13 has always run without it,
    the Mac mini's suite and the runs under 1.10 with it.
    - A model moment at the end of the search of `ansch_prior` (newrat): gap 2.0e-3, bound 7.5e-4, the objective within 7.4e-6 of MATLAB's. Fails on arm64 with
      bounds checking and on x86_64 under Julia 1.10 without it; within the bound on arm64 without it (3.5e-4) and on x86_64 with it.
    - **The search of `ansch_gmm` (csminwel alone) on x86_64 under Julia 1.13 without bounds checking, which is what a user runs there, ends in another place**:
      the objective is 0.0266 against MATLAB's 0.0062 (bound 2.2e-4), `psi2` is on its bound 0 and the covariance matrix of the estimates is not positive
      definite, so that the six quantities at the end fail (mode, value, standard errors, `Q`, model moments, J test). With bounds checking there, and in the
      other five settings, the end is within 2.7e-5 of MATLAB's objective. Ruled out as causes on the Mac Pro (each gave the good end): the number of BLAS and
      Julia threads, the other flags of the test runner, PATHSolver and Pardiso loaded, the 73 test files before this one in the same process, the
      floating-point mode. The replay of MATLAB's search, which checks the logic of csminwel, passes in every setting. Not corrected: the search is MATLAB's,
      and MATLAB's own four nudged runs stay within 2.2e-5; a fifth could leave too. A user who meets it can start `mode_compute = 4` from another point or
      follow it with another optimizer, as in MATLAB.
  - *Not compared*: the optimal weighting matrix of `rbc_gmm` (18 moments of a model with one shock, collinear to 1e-7 even when centered: gaps of 3e-10 to
    1.5e-9 were measured against a rule of 1e-9); the standard errors and the J test that follow from it are compared. The full optimal matrix of the other cases
    is compared at 1e-9 of the scale of each entry (`sqrt(W_ii W_jj)`), as the Hessian of `test/parity/hessian`.
  - *Settings of the test models changed after a first run* (README of the folder), because the case was degenerate in MATLAB itself or its weighting matrix was
    rounding noise: the parameters of `ansch_smm_search` (MATLAB's search ended on two bounds), the sample and scaling of `sw_gmm` and `nkm_gmm`, `prefilter = 1` in
    the RBC cases, `mode_check_neighbourhood_size = 0.3` in `ansch_prior`.
  - *Known discrepancies*: a linear model with `order = 2` stops in MATLAB (`Unrecognized field name "ghxx"`, SMM `"ghs2"`): Dynare.jl gives the moments of the
    linear solution. `mode_check` with `penalized_estimator`: mode_check.m adds the change of the penalty to its second curve instead of taking it out; Dynare.jl
    takes it out. `bandpass_filter` without values with SMM stops in MATLAB (`"passband"`): Dynare.jl uses [6, 32]. Calibrated measurement errors are ignored by GMM
    without a word in MATLAB: Dynare.jl warns. With priors, `mh_replic > 0` runs an MCMC on the distance in MATLAB (undocumented for GMM and SMM): an error here. A
    `.mat` file without the variable `weighting_matrix`: MATLAB's own message isn't reached; Dynare.jl gives it. The default `mode_compute` is 13 (lsqnonlin) in the
    manual, 5 in MATLAB without the Optimization Toolbox: an error here unless the option is given.
  - *For the user's decision*: the factor `1 + 1/simulation_multiple` of SMM (pydynare #454, read in the code). MATLAB's standard errors lack it (its line would
    make them smaller, where the asymptotic covariance of SMM is larger by that factor), and Jtest.m multiplies the statistic by it where the usual statistic is divided by
    it. Dynare.jl gives MATLAB's numbers for now.
  - *SMM's random numbers*: Dynare.jl draws from `MersenneTwister(seed)`: the same numbers in every run and evaluation, but not MATLAB's;
    `method_of_moments!(context, field; smm_shocks = SMMShocks(structural, measurement))` takes MATLAB's. The stream may change between Julia versions.
  - *Manual against code*: "For SMM and IRF matching, you can choose an arbitrary order": stock 7.2 stops at order 3 and above. `oo_.mom.weighting_info` holds `Sw`
    and `Woptflag` only with GMM and SMM. The results of `verbose` are in `oo_.mom.verbose.gmm_stage_<i>_iter_<j>`. (`docs/src/orig` of this repository is an older
    manual, with other names for the results.)
  - *Test changed by the lead*: the check of `test/parity/irf_matching` that `mom_method = GMM` is refused now checks the error on `mode_compute = 13`.
  - *Not done*: `analytic_standard_errors`, `analytic_jacobian`, lsqnonlin, the MCMC with GMM or SMM, order 4 and above for SMM. Codes 180, 43, 44, 71 and 72 have
    no parity point here. No benchmark: the moments of the shocks (`gaussian_moments_kron`) are recomputed at every evaluation at orders 2 and 3, a place to look
    for speed.
- **E5b, DSGE-VAR (`estimation(dsge_var, dsge_varlag)`)** (2026-12-28; agent's port, inspected by the lead: every fixture regenerated identical;
  `test/parity/dsge_var`, 957 and 104 checks with each preprocessor). Ported from matlab/estimation/dsge_var_likelihood.m, check_dsge_var_model.m,
  var_sample_moments.m, makedataset.m, PosteriorIRF.m, PosteriorIRF_core1.m, PosteriorIRF_core2.m (Dynare 7.2) in `src/estimation/dsge_var.jl`, with hooks in
  `src/estimation/estimation.jl`. The observations of a DSGE-VAR have a type of their own (`DsgeVarSample`), for which the likelihood, the objective of the mode
  search, the posterior density, the smoothers and the posterior IRFs have methods: the ordinary likelihood code is unchanged (mode, objective and posterior
  density of fs2000 and Smets and Wouters identical to the bit before and after, the agent's check). Eight cases: four on the model of Dynare's test suite
  (close to Rabanal and Rubio-Ramirez, 2005), two of Smets and Wouters, a small model in levels and with `loglinear`. The likelihood at fixed points 1e-9 (largest
  gap 1.7e-11 on Smets and Wouters), the VAR at the mode, MATLAB's searches replayed (1e-9), the MCMC draws with MATLAB's random numbers (2e-15), the posterior
  IRFs (1e-13), the smoother. Results: `Dynare.dsge_var_results(context)` (`oo_.dsge_var.posterior_mode`), `Dynare.posterior_irf_bvardsge_results(context)`
  (`oo_.PosteriorIRF.bvardsge`). As in MATLAB the smoothers and forecasts are those of the DSGE model, on the sample with its initial observations.
  - *Errors as MATLAB's*: `presample`, `first_obs` not larger than the number of lags (so also the default 1), missing observations, measurement errors,
    correlated shocks, observation trends, a weight too small for a proper prior (code 51), `prefilter` with a non-zero steady state. `lik_init`, `kalman_algo`
    and `diffuse_filter` don't change the likelihood.
  - *Errors of Dynare.jl only*: OccBin constraints and `heteroskedastic_filter` (MATLAB's objective ignores both; its smoother doesn't), `analytic_derivation`,
    `bayesian_irf` with `dsge_var = inf` or `dsge_varlag = 0` (MATLAB stops with "Matrix must be positive definite." and a size mismatch), a model with unit
    roots with `lik_init` other than 1 (read in the code, not run).
  - *Listed as ill conditioned, by cause* (measured-noise criterion; `noise.csv` by the folder's `make_noise.m`, the standard perturbation of 1e-13 in 4 runs).
    All three were listed after a first comparison had missed the plain tolerance, and each has a cause that holds for the whole group listed: the Hessian of the two
    Smets and Wouters cases with its standard deviations and Laplace approximation (the likelihood inverts the second moments of 29 or 15 nearly collinear
    regressors, and hessian.m divides rounding of 1e-11 by the product of two small steps: gap 2e-4 against 1e-6); the end of the newrat search with an infinite
    weight, on the upper bound of a prior (8.5e-5 against 1e-6; Dynare.jl's value is the lower one); the points of the small model in levels (moments not centred, a
    covariance matrix that is a difference of numbers 1e4 times larger: 4.5e-9 against 1e-9 at the weight 25). The ends of the other searches keep the plain
    tolerances, and hold on the Mac Pro too.
  - *Found by the first run on the Mac Pro* (2026-12-28, both Julia versions, both preprocessors): four checks of "other options" compared the objective of
    `growth.mod` at its starting values with the plain rule, and missed it there (-419.6924032721556 against MATLAB's -419.69240393481948 of the M4: 1.6e-9
    relative; 6.8e-10 on the M4). They are points of the same likelihood as the group listed above and were left out of it by oversight: `make_behaviour.m` now
    measures MATLAB's own move there (`behaviour_noise.csv`: 6.3e-7 under the standard perturbation, the size of the gap), and the test applies the measured-noise
    criterion to them. `matlab_behaviour.txt` came out identical in that run. The case without lags moves by 1.5e-11 and keeps the plain rule.
  - *Faults of Dynare's code, reproduced*: the sample size of the likelihood counts the initial observations (`nobs + dsge_varlag`), while the sums of the sample
    moments have `nobs` terms, so that the prior has `weight*(nobs + lags)` artificial observations; the VAR always has a constant (`dynare_estimation_init.m` sets
    `options_.noconstant = 0` in both branches of its test: the option `noconstant` has no effect, and Dynare.jl refuses it); `relative_irf` changes the IRFs of the
    DSGE model, not those of the VAR drawn in the same panels (read in the code). dsge_var_likelihood.m takes `log(det(.))` of matrices whose determinant can
    overflow with many variables and lags; Dynare.jl takes the logarithm from the LU decomposition, the same number where MATLAB has one. It doesn't set its
    outputs 6 and later at a point rejected before the solution of the model (an error in MATLAB for a caller that asks for them).
  - *Manual against code*: `mode_compute = 5` "is not compatible with [...] DSGE-VAR models": no check in the code, 5 is the default, and it runs. `dsge_var`: "k
    is the number of estimated parameters": the code takes the number of coefficients of an equation of the VAR (`lags*n + 1`). `oo_.dsge_var.posterior_mode`
    also has `iXX` and `prior`, which the manual doesn't list.
  - *Not done or not tested*: the three files of Dynare's test suite don't run unchanged (`optim=('NumgradAlgorithm',3)` and `silent_optimizer` are refused by
    `estimation`, and `datafile` doesn't read `.m` files): `cases.txt` replaces the command on both sides. Codes 52 and 53 are compared by their message only (only
    rounding can give them). With `dsge_var`: the slice sampler, `mode_check`, the optimizers other than csminwel and newrat, `load_mh_file`, forecasts, the errors
    for OccBin and unit roots. No benchmark: the likelihood allocates its matrices at each evaluation.
- **I1 and I2, `identification` at order 1, at one point** (2026-12-28; agent's port, inspected by the lead: the five fixture files regenerated identical;
  `test/parity/identification`, 2310 checks with each preprocessor). Ported from matlab/+identification/run.m, analysis.m, get_jacobians.m,
  get_minimal_state_representation.m, numerical_objective.m, checks.m, checks_via_subsets.m, bruteforce.m, cosn.m, display.m and
  +pruned_SS/pruned_state_space_system.m at order 1 (Dynare 7.2) in `src/identification/`. The Jacobians of the moments (Iskrev), of the spectrum (Qu and
  Tkachenko), of the minimal system (Komunjer and Ng), of the reduced form and of the model; ranks, unidentified and collinear parameters, the subset checks, the
  brute-force search, MATLAB's report. 12 models of Dynare's test suite, Smets and Wouters and the NKM without its constraint (40 cases): Jacobians and collinearity
  coefficients at 1e-9 of the largest element of each column; ranks, sets and the text of the report exactly; condition numbers 1e-6 relative (or 1e-13 on their
  inverse, which decides for a singular matrix).
  - *The minimal system: the reference is MATLAB with a correction of three lines* (`fixed_minimal.m`; the stock ranks and sets are in the fixtures too). When the
    solution has uncontrollable or unobservable states, get_minimal_state_representation.m takes the derivatives of the wrong states (the first rows of the
    orthogonal matrix of the first staircase, which are the uncontrollable states; pydynare #729, confirmed). Stock MATLAB says that every parameter of Smets and
    Wouters is identified by the minimal system at the prior mean (rank 281 of 281); with the correction the rank is 279, and the moments, the spectrum and the
    minimal system all find `[cmap, crhopinf]` and `[cmaw, crhow]`, as the header of Dynare's own file says. The rank is also wrong in `cgg` (it is why the criteria
    "differ due to numerical errors" in `cgg_criteria_differ.mod`), `as2007_kronflags` and `as2007` without `estimated_params`. Candidate for a report; **to confirm
    with the user** (the rule: stock 7.2 is the target, and the fixes are implemented).
  - *Other departures from MATLAB*: `checks_via_subsets` with the default `tol_rank` (#111, confirmed: MATLAB compares with the characters of `'robust'` and
    reports every parameter as not identified in the spectrum when the rank is deficient; Dynare.jl uses the tolerance of the rank). `Mco` and `jweak` of a
    singular spectrum matrix come from eigenvalues, not from `inv` of the singular matrix (0.90 for 1 in `as2007_kronflags` at the prior mean). No solution at
    the point: an error with MATLAB's message, where MATLAB draws up to 50 points from the prior. MATLAB fails and Dynare.jl runs: one parameter with
    `checks_via_subsets` (#112), `checks_via_subsets` when the moments are left out (`display.m:133`), one endogenous variable (#868). `load_ident_files` fails in
    MATLAB (#410): refused here. With `diffuse_filter` or `lik_init = 3` MATLAB doesn't check whether the `steady_state_model` block changes parameters, and
    stays in mode 0: reproduced, with a warning.
  - *The identification strength and the graphs are left out with a warning*, not an error, because the strength is on by default and a plain `identification;`
    would otherwise always fail. Missing outputs: `ide_hess` (except `params`), `si_dMOMENTSnorm`, `si_dREDUCEDFORMnorm`, `si_dDYNAMICnorm`. MATLAB's strength step
    also takes rows out of the reduced form and of the dynamic model before their checks: their `cond`, `Mco` and `Pco` then differ from a default MATLAB run
    (seen in `kron_strength`); Dynare.jl gives those of `no_identification_strength`.
  - *Listed as ill conditioned, by cause* (measured-noise criterion, `noise.csv` by the folder's `make_noise.m`): everything in the modes with finite differences
    (-1, -2), and `Mco` of the spectrum where its matrix is singular.
  - *Not compared*: the elements of `dMINIMAL` and its `cond`, `Mco` and `Pco` when the minimal system has fewer states than the solution (they depend on an
    arbitrary orthogonal basis); its singular values, ranks and sets are. With a null space of two or more vectors, only the number of `indno` sets and the
    parameters in them.
  - *Commands changed from Dynare's files* (README of the folder, `margins.csv`): another `tol_rank` in the cases where the default (`'robust'`, about 1e-14)
    fell within rounding of a singular value (`kron_*`, `kim2_*`, `cgg_no_estimated`, `fwd_varobs_x`), `tol_deriv = 1e-5` in `kron_mode_m1`, `kron_prior_mean`
    without the spectrum, the brute-force search of `kim2` up to groups of one. The rank closest to a rounding decision is the minimal system of `sw_prior_mean`
    (5e-14 against a tolerance of 8.5e-13, in mode -2 because three parameters of Smets and Wouters have no value); `sw_mode_0` checks the same with exact
    derivatives and `tol_rank = 1e-8`. To watch on the Mac Pro.
  - `estimated_params` without priors is accepted when the `.mod` file has an `identification` command (the starting values are studied, as in MATLAB).
  - *Manual against code*: the manual gives `tol_rank` a default of 1e-10, the code `'robust'`. `no_identification_moments` and `no_identification_reducedform` have
    no effect unless `no_identification_strength` is given and `advanced` isn't (reproduced).
  - *pydynare's entries*: #729, #111, #112, #868, #410 confirmed in MATLAB (above). #101 not reachable at order 1. #102, #103, #107, #982 (the strength) and #105,
    #106, #114, #826, #978, #981 (the Monte Carlo analysis): not ported. #979, #880: orders 2 and 3. #108: 6.5 only. #109: Dynare.jl stops with MATLAB's message.
    #113: only by calling `bruteforce` directly. #100, #104: files that are not used.
  - *Kernel to move*: the Jacobian of the moments solves one Lyapunov equation per parameter, each with its own Schur decomposition; the solver with several
    right-hand sides of E8 (`LyapunovSolver`) belongs in LinearRationalExpectations and would serve both.
  - *Not done*: orders 2 and 3, the Monte Carlo analysis (`prior_mc > 1`), the strength, the graphs, `ramsey_policy` and `discretionary_policy`;
    `parameter_set = posterior_*` has no parity test (only the error without an estimation). No benchmark.
- **P2, the `shock_paths` block** (2026-12-28; agent's port, inspected by the lead: the MATLAB script rerun by the lead gives the committed
  `fixtures.csv` and `info.csv`; `test/parity/shock_paths`, 89 cases, 1584 checks with the 7.2 preprocessor, 5 with the pinned one, which
  doesn't know the block). Ported from the `M_.shock_paths` branches of matlab/perfect-foresight-models/make_ex_.m, perfect_foresight_setup.m,
  perfect_foresight_solver.m and perfect_foresight_with_expectation_errors_setup.m (Dynare 7.2) and from what the 7.2 preprocessor writes
  for the block in MATLAB's `driver.m` and `+<model>/shock_paths_<i>.m`, in `src/perfectforesight/shock_paths.jl`. The expressions are
  evaluated from a fixed table of operators and functions (no `eval`); the controlled paths of the block go through the code of
  `perfect_foresight_controlled_paths`. Models: `ramst` and an RBC model of Dynare's and pydynare's tests, a backward model, Smets and
  Wouters (2007) and the model of `NKM.mod` (without its bound, with the bound as a `max`, and as a complementarity condition).
  - *Agreement*: the values of the block (`oo_.exo_simul`, `oo_.exo_steady_state`, `oo_.pfwee.shocks_info`, `terminal_info`) are equal to
    MATLAB's; two cases whose values go through the mathematical library are held to 1e-14 (measured 2e-18 and 0). Endogenous paths, steady
    states and residuals within 1e-9 (largest gap 1.4e-11, on Smets and Wouters); status, iterations and homotopy exactly.
  - *A fault of the 7.2 preprocessor that is not in DYNARE_BUGS.md*: the JSON of `prev.x(k)` and `learnt_in(p).x(k)` has no `k`
    (`NamespaceQualifiedVariableNode::writeJsonOutput` in ExprNode.cc writes the lag for `self` and `database` only), so the JSON is
    another, valid expression and the result would be wrong without a word. When a block uses these scopes Dynare.jl runs the preprocessor
    a second time in MATLAB mode, in a temporary folder, reads the lags from `+<model>/shock_paths_<i>.m`, and stops if the two outputs
    don't name the same variables. A report candidate; a patch in `preprocessor/patches` would not help with the stock binary.
  - *pydynare's entries*: #408 (the options are separated by a blank, not a comma: `shock_paths(learnt_in=1 overwrite)`) confirmed in
    MATLAB (`pf_options_comma`). #409 confirmed and repaired (`json_shock_paths`). #160 and #161 are in the code shared with
    `perfect_foresight_controlled_paths`, compared there, not rerun with this block. #162 can't be reached (`shocks(learnt_in=...)` is
    refused beside `shock_paths`).
  - *Where MATLAB 7.2 fails or surprises*: it stops ("Too many input arguments.") when a block with an integer `learnt_in` and one with
    a date are learnt in the same period (`block_idx = [block_idx; find(...)]` is a column and the loop runs over columns): Dynare.jl
    applies both, the integer one first, and the test compares with a case that has the same solution in MATLAB. `learnt_in(DATE).x`
    with a date after the block's own: NaN in MATLAB, then a failed simulation; an error in Dynare.jl. Index errors of MATLAB (a lag in
    the first period, `prev` in the first informational period, a lead beyond the end, `end` in a backward model) are errors that name
    the variable and the period. Periods outside the simulation or before `learnt_in`, and blocks learnt after the last period, are
    ignored in silence by MATLAB (a `shocks` block stops): the same in Dynare.jl, with a warning. With `end` in a block, the period
    after the last one is the terminal condition for every variable of the block: the same. After a setup with a permanent shock,
    `initval.x` is the terminal value, so a second setup applies the shock twice: the same (the context is then that of an `endval` block).
  - *Manual against code*: `initval.VARIABLE` is said to come from the `initval` block: the code reads the current steady state at the
    setup (for a controlled path, at the block). `self.VARIABLE` is said to refer to the variable being defined or to a previous
    stanza: a later stanza is accepted and gives the value before the block. `endval_steady` is said to be enabled by a period `end`: the
    code recomputes the terminal steady state for every file with a `shock_paths` block. `learnt_in(P).x` is said to refer to the block
    with that `learnt_in`: it is the information of period P, whether a block has it or not.
  - *Preprocessor*: `shocks`, `mshocks`, `endval` and `perfect_foresight_controlled_paths` in the same file are refused, a `shocks`
    block with variances only too: the block can't be added to a file made for estimation or `stoch_simul` (`sw2007.mod` and `nkm.mod`
    of the folder are cut before `shocks`). With the pinned preprocessor the lines of the block become native lines, for which Dynare.jl
    raises an error that names the block and `DYNARE_PREPROCESSOR`; a line that begins with `var x;` stops that preprocessor itself, and
    its message now carries the same sentence (`src/DynarePreprocessor.jl`).
  - *Steady state*: with a permanent shock the terminal steady state of `ramst.mod`, solved numerically from the old one, stops up to
    9e-5 from MATLAB's at the default tolerance (the two split the static model into different blocks, as in `controlled_paths`); the
    model has a closed form in most cases and `steady_tolf = 1e-13` in the six others (`suite_*`, `manual_*`).
  - *Not done*: values from a database (`DATABASE_NAME.VARIABLE_NAME`, the command `database`: a MATLAB `table` or `dseries`) and
    external functions in the expressions: errors. A `database` command that no value uses goes unnoticed (it is not in the JSON; MATLAB
    stops if the object doesn't exist). No case for the block with `initval_file`, with the `datafile` of either setup, with
    `nopreprocessing`, with more than one lag on exogenous variables, or with `stack_solve_algo` 8 to 10. The older interfaces
    `scenario!` (an error with the block) and `perfect_foresight!` (doesn't read the block) are untouched; `extended_path` ignores the
    `var` stanzas, as MATLAB with its default `innovation_distribution`. No benchmark.
- **Periods written as a date plus an integer (`2001Y+2`) lost the integer in `shocks` and `mshocks` blocks (fixed 2026-12-28).** Found by
  the agent of `shock_paths`, confirmed by the lead: both preprocessors write such a period `dates('2001Y')+2`, and `parse_dynare_date`
  (`src/initialization.jl`) read the date and dropped the rest without a word, so the shock came in the wrong period (and an annual date
  such as `2001Y` was not read there at all). `shock_period_list` now reads its periods with `simulation_date`
  (`src/perfectforesight/deterministic_simulation.jl`), which reads annual dates and these sums; the `learnt_in` option and the controlled
  paths went through it already and read the sums since the `shock_paths` commit. Four cases added to `test/parity/controlled_paths`
  (`dates_sum_shocks`, `dates_sum_mshocks`, `dates_sum_controlled`, `dates_sum_ee`; MATLAB script rerun by the lead: the rows of the 109
  earlier cases are identical): the exogenous paths are equal to MATLAB's, the endogenous ones within 1.6e-15. The grammar has no date
  minus an integer.
- **E12, more options of `estimation`** (2026-12-28; agent's port, inspected by the lead: the three MATLAB scripts rerun by the lead into
  an empty folder give the committed text fixtures; of the nine `.mat` files seven have the same content and the two `_results.mat` differ
  in MATLAB's run times only; `test/parity/estimation_options4`, 1388 checks with each preprocessor). Ported from
  matlab/estimation/dynare_estimation.m, dynare_estimation_1.m, dynare_estimation_init.m, posterior_sampler_initialization.m,
  load_last_mh_history_file.m, compute_posterior_covariance_matrix.m, fill_mh_mode.m, endogenous_prior.m, the call of it in
  dsge_likelihood.m, matlab/optimization/numgrad3.m, numgrad3_.m, numgrad5.m, numgrad5_.m, dynare_minimize_objective.m,
  matlab/check_list_of_variables.m, matlab/kalman/store_smoother_results.m and matlab/load_m_file_data_legacy.m (Dynare 7.2) in
  `src/estimation/estimation_steps.jl`, `mcmc_restart.jl`, `recursive_estimation.jl`, `endogenous_prior.jl`, `m_datafile.jl` and
  `csminwel.jl`. Models: Smets and Wouters (2007) with five estimated parameters on 30 to 70 observations, and the NKM with its
  constraint and five estimated parameters.
  - *What is compared* (1e-9 for every number, no point listed as ill conditioned): the four gradient formulas at two points with two
    steps; MATLAB's mode searches replayed evaluation by evaluation (the points asked for within 4.6e-15, the objective at the ends
    within 1.5e-13); at given parameters the mode, covariance and Laplace approximation (2.5e-14), the smoother (1.3e-11), forecasts
    (1.3e-12) and the recursive samples (3.5e-11); the MCMCs replayed with MATLAB's random numbers, from MATLAB's files of the
    previous run (draws and log posteriors within 3.2e-12). The commands' own searches are reported, not compared: with csminwel they
    end within 1e-5 of MATLAB's minus log posterior (0.03 at 54727 with `endogenous_prior`), with newrat stopped after one to three
    iterations further (-826.3816 against -826.1966 on the NKM), as recorded for newrat (`test/parity/newrat/README.md`).
  - *A `.m` data file* is read, not run: assignments of numbers and of matrices of numbers only, any other statement is an error
    that says to save the data as `.csv` or `.mat`.
  - *Changed behaviour*: csminwel's random numbers in `estimation` go on from one search to the next and follow `set_dynare_seed`, as
    MATLAB's (each search restarted at seed 0 before). `NumgradAlgorithm` 3, 5, 13 and 15 are accepted by `osr` and
    `method_of_moments` too (the same reader of `optim`), without a parity test of their own.
  - *Where Dynare.jl departs from MATLAB*: `dirname` moves the files that the estimation writes (`metropolis`, `graphs`, `output`); the
    saved context and the files of later commands stay in the model's folder (MATLAB: `M_.dname` stays changed). `cova_compute = 0`
    after newrat: MATLAB still writes newrat's outer-product Hessian in `_mode.mat`, the saved context has no covariance; with an MCMC
    on the Hessian MATLAB stops after the mode search, Dynare.jl before it. `load_results_after_load_mh` with MATLAB's files: the
    convergence diagnostics are computed again. `selected_variables_only` doesn't persist for a later `calib_smoother`. With MATLAB's
    files of a previous MCMC the chains get new random streams. The figures of the recursive forecasts are not drawn under `nograph`
    (MATLAB draws them whatever, pydynare #59).
  - *Still errors*: `huge_number` with `mode_check` and a parameter with an infinite bound (`mode_check_grid` has 1e7 written in);
    `mh_initialize_from_previous_mcmc` with the slice sampler from the prior; `endogenous_prior` with `lik_init` 4 or 5, with
    `dsge_var` or with OccBin's inversion filter (MATLAB ignores it in the last two); recursive estimation after a `data` command; a
    rolling window without `nobs` (MATLAB stops at the second window).
  - *Faults of Dynare 7.2*: `mh_initialize_from_previous_mcmc` with several chains stops (#363, confirmed in MATLAB; Dynare.jl starts
    the chains). A mode file without Hessian with `cova_compute = 1` stops with "Arrays have incompatible sizes" (#472, confirmed).
    By reading: #19 (`numgrad3_.m` takes the wrong output for its exit flag; no effect on the gradient), #59, #604 (the folder of
    the previous MCMC must have the previous model's name; Dynare.jl accepts a folder with the files of one model). New, not in
    pydynare's list: `numgrad5_.m` doesn't put a parameter back after its derivative (reproduced: the later derivatives are taken
    with it at `x - 2h`); `check_mode_file.m` stops with "Unrecognized field name" on an old mode file with another number of
    parameters. Report candidates.
  - *Manual against code*: the manual doesn't say that `_directory`, `_record` and `_prior` have no effect without
    `mh_initialize_from_previous_mcmc` (Dynare.jl warns), nor that the recursive searches start from the first sample's mode.
  - *Not done*: `RecursiveForecast` after an MCMC is not compared with MATLAB (only that it takes the right moments);
    `endogenous_prior` with an MCMC or missing observations; `test/parity/dsge_var/cases.txt` still replaces
    `optim=('NumgradAlgorithm',3)` and `silent_optimizer` (restoring them means remaking those fixtures). No benchmark.
- **I3, `identification`: the strength, the Monte Carlo sample and the figures** (2026-12-28; agent's port, inspected by the lead: the
  MATLAB script rerun by the lead gives the six committed files; `test/parity/identification_strength`, 26 cases, 3054 and 26 checks with
  each preprocessor; `test/parity/identification` now 2354 checks). Ported from matlab/+identification/analysis.m (the strength),
  simulated_moment_uncertainty.m, run.m (the sample), display.m, plot.m, matlab/+gsa/monte_carlo_filtering_analysis.m,
  stability_mapping_univariate.m, smirnov_test.m, stability_mapping_bivariate.m, scatter_mcf.m and @dprior/draw.m (Dynare 7.2) in
  `src/identification/strength.jl`, `sample.jl`, `graphs.jl`. Models: Smets and Wouters, the NKM without its constraint, as2007, kim2,
  fs2000_corr, a unit root, and a small model written for the limit cases.
  - *Tolerances*: the information matrix 1e-9 of the scale of each entry (1e-6 with finite differences or simulated moments, the rule
    of `test/parity/hessian`); strengths 1e-6; norms and the data of the figures 1e-8; ranks, sets, rows and the text of the report
    exactly. Not compared, by cause: the collinearity coefficients and condition numbers of matrices without full rank, those of a
    minimal system with fewer states than the solution (an arbitrary basis), the vectors of a null space of two or more dimensions.
  - *The simulated sample enters the information matrix* (through the derivatives of the predicted state): the test gives Dynare.jl
    MATLAB's samples, normal numbers (rounded to six decimals on both sides) and prior draws from a file. A run of its own uses its own
    generator with a fixed seed (`IdentificationDraws`), so its strengths are as close to MATLAB's as two samples of `periods`
    observations are.
  - ***The reference is MATLAB 7.2 with named corrections*** (exact text replacements in copies of Dynare's files in the temporary
    folder, `recorded_identification.m`), because the stock files stop with an error in 8 of the 26 cases and give another result in 10 more (rounding noise from a singular
    information matrix, a faulty formula, or last bits only); every case is also run on the stock files and `stock.csv` lists where
    the two differ. **A decision for the user**, with that of the minimal system (I1):
    keep the corrected results, or give stock 7.2's where it gives a number. Faults of Dynare 7.2 confirmed in MATLAB and corrected in
    the reference: pydynare #105 (Smets and Wouters with `prior_mc`: the first draw has no minimal system and the command stops), #106,
    #107, #826, #978, #981. New ones, not in pydynare's list, confirmed in MATLAB: with `normalize_jacobians = 0` the sample stops
    (`ind_dMINIMAL` undefined, analysis.m:509); `prior_range` never ends with a prior of infinite support (the draw is between `p3` and
    `p4`; the stock pass has a guard, so `stock.csv` shows the guard's message); a row of a Jacobian that is zero at a draw is divided
    by zero and `rank` stops; the report of a sample never has the minimal system (display.m:104); with `useautocorr` the simulated
    moments are autocovariances; `lik_init = 3` gives an information matrix with zero derivatives of the initial variance; a singular
    information matrix is divided by (the norms of rows that depend on unidentified combinations are rounding errors); moments ruled
    out at the point are used for the draws. By reading only: a sample saved in several files loses the norms of the first ones
    (run.m:809). Report candidates.
  - *A variance that rounding made negative* (2026-12-29): where the information matrix of the identified parameters is singular to
    rounding, a diagonal element of its inverse can be negative (`kron_strength` of `test/parity/identification`, `tol_rank = 1e-12`:
    -1.1e15 on arm64 under Julia 1.13.6, positive on the other set-ups). MATLAB's `sqrt` then gives that parameter a complex standard
    error and a complex strength (analysis.m:332 and 375, by reading: not run to that point); Dynare.jl gives NaN (`sqrt_or_nan`). Until
    this fix it stopped with a `DomainError`.
  - *Other entries*: #102 (with the default `tol_rank` the test of the smallest eigenvalue compares with the characters of `'robust'`;
    with a number it is absolute: here relative to the matrix) and #982 by reading, no case. #103 (without priors MATLAB always
    simulates the moments): reproduced. #114: not reachable.
  - *Fewer shocks than observed variables* (kim2): MATLAB's univariate filter ends with an error or with a matrix by the sign of a
    rounding error (here an error, so the moments are simulated); Dynare.jl always simulates the moments there. The `kim2_*` fixtures
    could differ on another machine: to watch on the Mac Pro.
  - *Rows of the reduced form and of the dynamic model with the strength*: MATLAB keeps those whose variance isn't exactly zero,
    Dynare.jl those with a derivative above `tol_deriv` for an identified parameter: the same rows in all the cases.
  - *Changed behaviour*: where the model has no solution at the point, up to 50 draws from the prior are tried, as MATLAB (an error at
    once before). The default of `prior_trunc` is that of the commands before (0 in Dynare 7.2); it was 1e-10. `prior_mc` without
    priors: a warning, one point.
  - *The existing test `test/parity/identification`* (lead's edit, from the agent's proposal): the checks that `prior_mc`,
    `prior_range`, `periods`, `replic` and `kalman_algo` are refused and that the strength is left out with a warning are gone with
    the port; its commands run with `nograph`; the lines of the reports about the simulated moments are left out on both sides (they
    are compared in the new folder); in the five `*_strength` cases every field of the reduced form and of the dynamic model is now
    compared (before: seven) but the vectors `REDUCEDFORM` and `DYNAMIC`, from which MATLAB doesn't take the rows out.
  - *The NKM in `analytic_derivation_mode = 0`*: the `steady_state_model` block sets a parameter, whose derivative is left out, so
    elements that don't move over the draws have a derivative and their norms are divided by zero, in both programs. The sample is
    compared in the default mode (-2); `nkm_mode_0` at one point only.
  - *Manual against code*: `periods` is also the length of the sample behind the asymptotic information matrix (the manual: only for
    simulated moments); with `kalman_algo = 2` the code uses the asymptotic matrix; `replic` is at least three times the number of
    moments; the first 100 periods are left out.
  - *Not done*: orders 2 and 3; `gsa_sample_file`, `load_ident_files`, `ramsey_policy` and `discretionary_policy` (errors);
    `heteroskedastic_filter`, `fast_kalman_filter`, `skewed_kalman_*` (errors); the Jacobians of the draws are not kept (their checks,
    singular values and norms are); the TeX loader files of the figures; `observation_trends` with the strength is untested. The
    figures were checked by their data, not as pictures (the agent looked at four: the parameter names beside the rows of the scatter
    matrix don't show). No benchmark.
- **E11, the analytic derivatives of the moments of GMM at order 1 (`analytic_standard_errors`, `analytic_jacobian`)** (2026-12-29; agent's port;
  `test/parity/mom_analytic`, 635 checks with each preprocessor). Ported from matlab/+mom/objective_function.m, standard_errors.m, run.m, mode_compute_gmm_smm.m and
  matlab/+pruned_SS/pruned_state_space_system.m at order 1 (Dynare 7.2) in `src/mom/moments_derivatives.jl`, on `params_derivs`. An and Schorfheide, Smets and Wouters, the NKM without its
  constraint, `rbc_gmm`: the derivatives of the moments within 1e-9 of the scale of each parameter (measured: 1e-11), the standard errors 1e-8 (measured: 5e-10), the gradient 1e-9; MATLAB's
  three searches by csminwel with the gradient replayed stage by stage, and the ends of Dynare.jl's own searches, with the measured-noise criterion.
  - *Correct where MATLAB is wrong* (measured, `matlab_behaviour.txt`; compared with MATLAB's own finite differences at 1e-6): a calibrated correlation beside an estimated one (the objective
    keeps the covariance, the derivatives the correlation: standard error 0.0491 against 0.0433 in the example; the fault recorded for E8); a parameter that isn't estimated but set by
    `steady_state_model` from estimated ones, held constant by the derivatives because run.m tests only the estimated ones (0.0292 against 0.0247). Dynare.jl takes `analytic_derivation_mode = -2`
    there, as `estimation`. In the NKM (`chi`) the matched moments don't depend on it, and both modes agree.
  - *MATLAB stops, Dynare.jl gives the result*: an estimated parameter that the steady state changes (run.m switches to mode -2, and `options_mom_` has no `dynatol`).
  - *With `analytic_jacobian` alone* run.m doesn't test for such parameters at all; Dynare.jl does.
  - *Manual against code*: `oo_.mom.model_moments_params_derivs` is documented for `analytic_standard_errors`; it is empty after the command (run.m's last call of the objective
    overwrites it). Dynare.jl: `method_of_moments_results().jacobian`. The manual doesn't say which optimizers use `analytic_jacobian`.
  - *For orders 2 and 3* (done since, E11b): `moments_jacobian` calls `first_order_moments_derivatives` for (dE_y, dVar_y, dVar_yi); a pruned-state-space function with the same three outputs fits in its place;
    `gmm_model_moments_jacobian`, `moments_gradient` and the standard errors don't depend on the order. The refusal is in `gmm_smm_options`.
  - *Lead's inspection (2026-12-29)*: the source read against the MATLAB files; the five MATLAB scripts rerun into an empty folder give identical files; 635 checks pass with and without
    `--check-bounds=yes`, with each preprocessor (M4). Two tolerances chosen by hand in the first delivery (the end of two searches of the small model, 1e-4; finite-difference standard errors, 1e-5)
    were sent back and replaced: the searches moved to a point in the interior with MATLAB's own movement measured (`make_behaviour_noise.m`; so small that the plain rule 1e-9 holds), the
    standard errors to 1e-8 (measured gap 4.3e-14). Three checks of refusals that no longer hold were replaced by the lead: the two analytic options in `test/parity/gmm_smm` (now the refusal at
    order 2), `dirname` in `test/parity/irf_matching` (taken out of the refused options; 580 checks for 581).
- **E11b, the analytic derivatives of the moments of GMM at orders 2 and 3** (2026-12-29; agent's port; `test/parity/mom_analytic23`, fixtures from the Mac Pro). Ported from
  matlab/+mom/objective_function.m, standard_errors.m, run.m and mode_compute_gmm_smm.m at `order > 1` (Dynare 7.2) in `src/mom/moments_derivatives.jl`, on `higher_order_params_derivs` and
  `pruned_moments_derivatives` (I4). Smets and Wouters with exact growth rates (order 2), the NKM without its constraint and an RBC (orders 2 and 3), An and Schorfheide (searches at orders 2
  and 3): the derivatives of the moments within 1e-9 of the scale of each parameter (measured: 8.4e-12 at most, 8.3e-11 in mode -2), the gradient 1e-9 (1.3e-11; 4.3e-11 in mode -2), the
  standard errors 1e-8 (3.0e-10); searches replayed (1.3e-11) and their ends with the measured-noise criterion (`sw_growth2`: the plain rule). The end of `ansch_stages2` asserts little:
  MATLAB's own perturbed runs end at `Q` 0.0258 or 0.0369, so that the bound of its J statistic is 156 for a value of 19.3.
  - ***The reference***: stock 7.2 at order 2 but for `nkm_order2`; at order 3 MATLAB with named corrections (`corrected_moments.m`), as for I4, and every case with the other files too
    (`stock_<case>.csv`). Three of the corrections of I4 reach the moments of GMM: `dghuss`, and the two parts of #879. With the stock files the derivatives at order 3 are off by 1 % to 1.5
    % of the largest one of the parameter and the standard errors by up to 41 % (NKM, `sigi`), 10 % (RBC), 2.6 % (An and Schorfheide); MATLAB's own finite differences agree with the
    corrected files. The spectrum and the Jacobian of the model (the other corrections of I4) are not used.
  - **#101 has a visible effect** (`sylvester3.m`, `i == n` for `i == 1`; new here, I4 says "no effect seen"): the derivative of the NKM's moments of order 2 with respect to `varphip` is off
    by 3.5e-7 of its scale on the Mac Pro; with the one-word correction MATLAB agrees with Dynare.jl within 4e-13. `sylvester3a.m` hides it down to its stopping rule, 1e-8. Rounding decides
    whether it occurs. It **may** also be the cause of the 6e-7 between orders 2 and 3 in `test/parity/params_derivs_order23/README.md` and `identification_order23/README.md`, which put it
    down to ill conditioning (an inference, not measured: those fixtures are from the Mac mini).
  - *Stock Dynare 7.2 stops* at order 3 and with `k_order_solver` (`verbosity`, #884), at orders 2 and 3 for a linear model (`ghxx`): Dynare.jl gives the derivatives there (order 1 for a
    linear model).
  - *Correct where MATLAB is wrong*, as at order 1: a calibrated correlation beside an estimated one, a parameter that `steady_state_model` sets from estimated ones; `dynatol` missing in
    mode -2.
  - *#964* (6.5 only: several `method_of_moments` statements of different orders) doesn't concern Dynare.jl, which needs the derivatives of the model of the order only.
  - *Manual against code*: nothing new at these orders; the manual doesn't say that the options work at orders 2 and 3, or that order 3 stops.
  - *Tests*: by the agent's runs on the Mac Pro (Julia 1.13.2), pinned preprocessor and 7.2 build, each with and without `--check-bounds=yes`: `mom_analytic23` 1024 in the four;
    `mom_analytic` 633 in the four (the refusals at orders 2 and 3 are now refusals at order 4, which MATLAB refuses; so in `gmm_smm`); `gmm_smm` 1543 and 6 broken, 1546 and 6 broken, and
    with `--check-bounds=yes` 1549 and 1552 (the broken ones are the existing marks of the end of `ansch_gmm` on x86_64 under Julia 1.13 without bounds checking); `params_derivs_order23` and
    `identification_order23` with the same counts in the four.
  - *Not done, not checked*: Smets and Wouters at order 3 (8860 pruned states: one matrix 628 MB, its derivatives 5.7 GB); no benchmark; arm64, Julia 1.10 and the full suite not run; an
    estimated variance (`EstVarShock`) at orders 2 and 3 has no test (the code follows order 1; MATLAB has standard errors only).
  - *For a speed step*: the autocovariances of the pruned state space at order 2 form powers of `A` with all their derivatives (`C*Ai*tmp` with `Ai = Ai*A` in
    `pruned_state_space_equations`); `x = A*x` from the right would replace products of `z x z` matrices by `z x y` ones. One evaluation with derivatives took 7.9 s for Smets and Wouters at
    order 2 and 9.6 s for the NKM at order 3 (Mac Pro, 4 threads, load above 50: not a benchmark).
- **E13, nonlinear filters** (2026-12-29). Ported from matlab/estimation/non_linear_dsge_likelihood.m, check_particle_filter_options.m, the parts for order > 1 of dynare_estimation_1.m and
  initial_estimation_checks.m, matlab/nonlinear-filters/ and the MEX files local_state_space_iteration_2 and _3 (Dynare 7.2).
  - *What is compared*: minus the log posterior, the log density of each period and the initial distribution at two points of 71 cases, on MATLAB's random numbers (relative gaps of the
    log posterior on the M4: nlkf 1.4e-12, sis 2.3e-11, apf 2.7e-11, gmf 1.3e-10, cpf 1.7e-10, gf 4.3e-10); mode searches evaluation by evaluation (objective within 1.6e-13, points asked for
    within 1.1e-16); MCMCs replayed (7.5e-14); the Hessian by the measured noise.
  - *Listed as ill conditioned*: `gf`, `gmf`, `cpf` with `murrayjonesparslow` (weights that are ratios of densities with nearly singular covariance matrices).
  - *Random numbers*: as MATLAB, each evaluation starts from the same seed, so the objective is a deterministic (for the samplers, discontinuous) function, and the global generator is left alone; the simulation of
    `nonlinear_filter_initialization = 2` uses the global generator and changes from one evaluation to the next.
  - Order 4 and more: MATLAB's code stops (undefined variable), so does Dynare.jl.
  - *Known discrepancies (the README of the folder has the full list, with the pydynare numbers)*:
    - **`resampling_method = smooth` with `pruning` does not have MATLAB's distribution** (mean of 200 seeds -234.09 against -233.73, KS distance 0.185, 1% bound 0.163): the method depends on the signs of
      eigenvectors, which OpenBLAS and MATLAB's LAPACK choose differently on the same matrix (330 of 1200). Without pruning the distributions agree.
    - Smets and Wouters at order 2: linear, so an error in both; with nonlinear growth rates only `sis` and `apf` have a result that rounding doesn't decide.
    - Reproduced faults of Dynare: #377, #380, #382, #385, #386, and two not in pydynare's list: `L'L` for `H` and `sqrt(H)` by element with correlated measurement errors; the pruned state at order 3 starts at
      three times its deviation.
    - Manual against code: `resampling_threshold` (observations, not particles), `initial_state_prior_std` (default 0.1, not 1, a variance), `nonlinear_filter_initialization = 3` (0.1 times the
      identity matrix), `gpf` (named in the manual, unknown to the preprocessor and to the code), `mixture_measurement_shocks` (no effect).
    - Preprocessor: the pinned build rejects the option `pruning` of `estimation` (syntax error); the particle options are the same in both builds.
  - *Lead's inspection (2026-12-29)*: the changes to `estimation.jl` read; the four MATLAB scripts rerun into an empty folder: every file equal in content but the rows and matrices of order 3,
    which differ in the last digits (2.3e-12 at most in `values.csv`; MATLAB's order-3 MEX files are not reproducible to the last bit). 1979 checks with and without `--check-bounds=yes`, with each
    preprocessor (M4); `test_estimation_options.jl` 50 (the refusal of `order = 2` replaced by that of `order = 0`), `estimation_options4` 1388, `sw2007` 83.
  - *The case that the delivery had left out* (`resampling_method = smooth` with pruning, first item above) **is back in the statistical comparison** (the lead's choice: a case is not left out
    because it may fail; the MATLAB sample by the folder's script). It passes the test's criterion narrowly (t = -2.45 against 4; Kolmogorov-Smirnov distance 0.190 against the 0.1% bound 0.195),
    and exceeds the 1% bound 0.163: the two programs probably don't have the same distribution there, for the reason given above. If it fails on another set-up it is marked broken there.
  - *Not done*: `hssmc` and `dsmh` not compared with MATLAB at order > 1; `mode_compute` 2, 9 and 101 at order > 1 not run;
    no benchmark (for a later speed step: the indices of the third derivatives are read again from `modfile.json` at every evaluation at order 3; the draws are the same at every evaluation and
    can be kept; the filters are serial).
- **E13b, the online filter** (2026-12-29; agent's port). Ported from matlab/estimation/online/online_auxiliary_filter.m, matlab/nonlinear-filters/solve_model_for_online_filter.m, the case
  `online` of check_posterior_sampler_options.m and what dynare_estimation_1.m, GetPosteriorParametersStatistics.m, PlotPosteriorDistributions.m and GetPosteriorMeanVariance.m do with it
  (Dynare 7.2), in `src/nonlinear_filters/online.jl`. Orders 1, 2 and 3. Results: `online_filter_results(context)`, the posterior statistics where the MCMC puts them, MATLAB's files in
  `<model>/online`.
  - *What is compared*: 22 runs on MATLAB's own random numbers (the NKM without its constraint, Smets and Wouters, the model of Dynare's `dsge_base_Liu_West.mod`; orders 1 to 3): every
    particle after every observation (parameters within 4.4e-14, states 7.4e-13, weights 5.1e-13), the number of tries (equal), the trajectories (9.7e-14), what is stored (posterior
    statistics 1.2e-14, classical smoother 4.5e-12); 40 seeds on each side with each program's own numbers (|t| <= 1.8, Kolmogorov-Smirnov distance <= 0.275 against 0.436); 33 commands that
    MATLAB refuses or runs.
  - *Not compared draw for draw*: `dsge_base_Liu_West.mod` with its own priors. The outcome of 44 of 150 draws from them changes in MATLAB when the parameters move by 1e-13 (residuals of the
    steady state up to 1e200 against a tolerance of 6e-6). Both programs run it; the particles are compared with narrower priors (0 of 150).
  - *Known discrepancies*: MATLAB stops at its graph with 3, 7, 8, 13, 14, 15, ... estimated parameters, Dynare.jl doesn't; no graph with `nograph` (#1002).
  - *Reproduced faults of Dynare*: #367 (the freeze of the kernel's variance), #378 (pruning at order 2), and two not in pydynare's list: the Student density of the first stage is evaluated
    at the squared distance squared again, and `liu_west_max_resampling_tries` stops the filter also when the last try succeeds.
  - *MATLAB can't, so an error here before the filter runs*: `bayesian_irf`, `moments_varendo`, `smoother`, `filter_step_ahead`, `forecast` after this sampler (without `sub_draws = 0`). Not
    in pydynare's list.
  - *Manual against code*: the manual has `liu_west_delta` under `particle_filter_options`, where it has no effect; it doesn't list the options of `posterior_sampler_options` for this
    sampler; `resampling_threshold` is a share of the number of observations; "works with k order local approximations": orders 1 to 3 only (order 4 stops in the likelihood at the initial
    values).
  - *Options that persist*: in MATLAB the sampler, `mode_compute = 0`, `cova_compute = 0` and `mh_replic = 0` stay for the estimation commands after this one; not in Dynare.jl (as with the
    slice sampler).
  - *Random numbers*: a run starts from the same seed and leaves the global generator alone; each particle has its own generator, so the results don't depend on the number of threads
    (particles in parallel).
  - *Tests*: by the agent's runs on the Mac Pro (Julia 1.13.2), `test/parity/online_filter` 628 of 628 with each preprocessor, with and without `--check-bounds=yes`; `particle_filters` 1980
    of 1980 (not run: the 7.2 build with `--check-bounds=yes`); `slice_sampler` 593 of 593 (pinned preprocessor, without it); `test_estimation_options.jl` 50 of 50 (7.2 build, without it).
  - *Not done, not checked*: arm64, Julia 1.10 and the full suite not run; no benchmark (MATLAB's filter is serial); no TeX file of the graph (the command doesn't support `tex`);
    `mode_compute = 11` stays "not supported yet" (MATLAB 7.2: a warning, then an error). OccBin, `dsge_var`, `heteroskedastic_filter`, `endogenous_prior`, `loglinear` are refused; that
    MATLAB's filter ignores them is read in its code, not run (except `loglinear` on the NKM, where MATLAB stops for another reason). Where a candidate of the second stage has a covariance
    matrix that isn't positive definite (estimated correlations), MATLAB stops at an unassigned output and Dynare.jl draws again: read in the code, no test.
- **E13, the posterior analyses at order 2 and 3** (2026-12-29; agent's port). Ported from the parts for order > 1 of matlab/estimation/PosteriorIRF_core1.m,
  matlab/moments/compute_moments_varendo.m, matlab/estimation/posterior_analysis.m, dsge_simulated_theoretical_covariance.m and dynare_estimation_1.m: `src/estimation/posterior_analysis.jl`,
  `posterior_analysis_nonlinear.jl`. Test `test/parity/posterior_order23` (fixtures: MATLAB R2025b, Mac Pro), on MATLAB's posterior draws and random numbers: the NKM at order 2 and 3, Smets
  and Wouters with nonlinear growth rates at order 2, `dsge_base2` at order 3.
  - *Manual against code*: none for `relative_irf` (the manual says that there is no multiplication by 100 above order 1). `options_.replic` (50) and `options_.drop` (100), which the
    generalised responses use, are not options of `estimation`; in MATLAB an earlier `stoch_simul(replic = ..., drop = ..., pruning)` changes them, and `pruning`, for the estimation (global
    `options_`; read in the code, not run), in Dynare.jl it doesn't. The option `pruning` of `estimation` decides for the responses and moments, whatever the filter's own
    (`particle_filter_options`).
  - *Faults of Dynare, same numbers here*: the responses of explosive simulations (no pruning) are `NaN`, and `PosteriorIRF_core1.m` leaves zeros in their place without a word, which count
    in the posterior statistics (Dynare.jl warns).
  - *Differences*: one state with a unit root (`nonlinear_filter_initialization = 3`): MATLAB's moments are `NaN` (`lyapunov_symm.m` has no unit-root test for a scalar equation), an error
    here, as MATLAB's own with more states. The errors of the smoother options come before the MCMC, not after.
  - *Read in the code, not run*: with an `hp_filter` left by an earlier `stoch_simul`, `compute_moments_varendo.m` says "Skipping computations" at order > 1 and goes on (no `return`).
  - *Ill conditioned, by cause*: every response with `relative_irf` at order > 1 (shocks of 0.01; differences of levels near 1).
  - *Order 3 without pruning: the simulation in deviations* (2026-12-29/30). One check, `nkm3` (mean, median and deciles of the responses with `relative_irf`), failed the measured-noise
    criterion: gaps of 3e-15 where MATLAB's results move by less than 2.2e-16. Cause: `simult_!` (`src/stoch_simul.jl`) kept the levels at order 3 without pruning and subtracted the steady
    state in every period, so that the rounding of the levels entered the states. It now carries the deviations from one period to the next at order 3 (order 2 stays in levels, as
    `simult_.m`): the gaps are at most 7.4e-17 (the agent's measurement) and the check passes. That MATLAB's MEX file `k_order_simul` works in deviations is inferred from this agreement:
    its source is not in the install. The change moves the last bits of every simulation at order 3 without pruning. With it, by the lead's runs on the Mac Pro (Julia 1.13.2):
    `posterior_order23` 333, and unchanged counts in `stoch_simul` (1179 + 1 broken), `gmm_smm` (1543 + 6 broken; 1549 with bounds checking), `irf_matching`, `particle_filters`,
    `planner_objective`, `no_lags`, `online_filter`, `varexo_det_order2`, `mom_analytic23`, `small_commands`, `small_commands2` and `forecast`. Not run with it yet: arm64, Julia 1.10.
  - *Tests*: by the agent's runs on the Mac Pro (Julia 1.13.2), `posterior_order23` 328 passed and 1 broken with the pinned preprocessor, 338 and 1 with the 7.2 build, the same with and
    without `--check-bounds=yes`.
  - *Not done, not checked*: Julia 1.10 and arm64 not run; no timing against MATLAB (the generalised responses simulate 2 x 50 x (irf + 100) periods for each draw and shock, in one thread);
    `estimation(pruning)` at order 1 (MATLAB then takes its moments from `pruned_state_space_system.m` at order 1, Dynare.jl from `th_autocovariances`, as before) not compared; MATLAB's
    marginal density in the short chains is compared where it is finite (seven of the nine cases).
- **I4, `identification` at orders 2 and 3** (2026-12-29; agent's port). Ported from matlab/+identification/get_perturbation_params_derivs.m (the parts for order > 1), get_perturbation_params_derivs_numerical_objective.m,
  unfold_g3.m, get_jacobians.m, numerical_objective.m, analysis.m, run.m, display.m and matlab/+pruned_SS/pruned_state_space_system.m with `compute_derivs = 1` (with prodmom_deriv.m, by Isserlis' theorem) (Dynare 7.2), in
  `src/params_derivs_order23.jl`, `src/pruned_state_space_derivs.jl` and `src/identification/`.
  - *How*: a matrix type that carries its derivatives with respect to all the parameters (`DerivedMatrix`: products, Kronecker products, block matrices, linear solves, Lyapunov equations). The equations of the decision rule and those of the pruned state space are
    written once; the pruned state space is the function that GMM and `stoch_simul` use, made generic, not a second one (`test/parity/gmm_smm` unchanged). The derivatives of the model come from forward differentiation of `SparseDynamicG2!`
    and `SparseDynamicG3!`: the fourth derivatives that MATLAB needs (`dynamic_g4`), and the preprocessor's parameter derivatives, are not used.
  - *Modes* (`analytic_derivation_mode`) 0, -1, -2 as MATLAB; 1 goes back to 0 with MATLAB's message.
  - *What the orders change*: moments and spectrum of the pruned state space (Mutschler, 2015), more rows in the reduced form and the dynamic model (a sparse matrix here), the minimal system of order 1 with the mean of the order (it **is** computed: the
    manual and the code agree), the strength always from simulated moments. The sample (`prior_mc`), `advanced`, `checks_via_subsets`, `useautocorr` work as at order 1.
  - *Tests*: the NKM without its constraint, An and Schorfheide (2007) not linearized with three correlated shocks, Brock and Mirman, Kim, fs2000 with correlated shocks. Decision-rule derivatives 1e-9 of the scale of each array; pruned state space and its
    derivatives 1e-9; Jacobians 1e-8 per column; ranks, sets and reports exactly. Smets and Wouters is linear: no order 2 (below).
  - ***The reference is MATLAB 7.2 with named corrections*** (`corrected_derivs.m`, `corrected_order23.m`), as for I1 and I3; every case also runs with the stock files (`stock.csv`, `pruned_stock.csv`). **A decision for the user**, with those of I1 and I3. The faults change answers: at order 3 stock MATLAB
    says that all parameters of Brock and Mirman are identified by the moments (rank 5; right: 4, the standard error and `sigA` enter as a product), and gives `as2007` 19 for 18. MATLAB's own finite differences (mode -1) agree with the corrected files: gap of the Jacobian of the moments 54 % and
    160 % of a column with the stock files, below 1e-5 and 1e-7 with the corrected ones (`gaps.csv`).
  - *Known discrepancies (faults of Dynare 7.2; candidates for reports)*:
    - **New: `dghuss`** (get_perturbation_params_derivs.m, order 3, modes 0 and -2, two or more shocks): `P_uu_u` has the permutation `[1,3,4,2]` for `[1,3,2,4]`. Error 0.3 % to 5 % of the largest element. Corrected here.
    - **New: the spectrum at order 3** (get_jacobians.m, modes 0 and -2) takes only the covariance of the innovations as dependent on the standard errors and correlations; `A`, `B`, `C`, `D` depend on them by `ghs2`, `ghxss`, `ghuss`. Corrected.
    - **New: `DYNAMIC` at order 3** has the third derivatives without their symmetric elements, `dDYNAMIC` with them. Corrected.
    - **New: the spectral density at order 3** (get_jacobians.m and numerical_objective.m, all modes) takes the innovations of the pruned state space as white noise, but `kron(xf(-1), kron(u, u))` has the mean `kron(xf(-1), vec(Sigma_e))` given the past (the moments take it into
      account, `E_inovzlag1`). Its integral is 1.13 to 1.57 times the variance of `y`, `p`, `R` in An and Schorfheide's model and 0.70 times in Brock and Mirman's (1 at order 2). Corrected: the mean goes into `A` and `C` (`pruned_spectral_form`). It changes the Gram matrix by about 70 % in these two, by 6e-5 in the NKM; no rank changes in the cases tested.
    - #879 confirmed in MATLAB, both parts (the last standard error or correlation in `dE_xrdxf`; the variance of the next lag in `dVar_yi`). Corrected. Its "dVar_zi uses Var_zi after its update" matters for every parameter, not only for the shocks'.
    - #880 confirmed (`dg2` twice in `dDYNAMIC`). Corrected.
    - #979 confirmed (Smets and Wouters at order 2: "Unrecognized field name ghxx"). Dynare.jl analyses the model at order 1 with a warning, as `stoch_simul` does.
    - #101 (`sylvester3`, a 2 x 2 block at column `n`): reachable at orders 2 and 3, where `c` has more columns than `a` has rows; no effect seen in these models (an effect of 3.5e-7 was seen since in the moments of GMM at order 2, E11b; the refinement of `sylvester3a` follows). Not copied since I0.
    - #883 confirmed: two order-3 solutions in a row differ by up to 3.5e-15 of the scale (3.7e-13 for `kim2`). The order-3 fixtures are not reproducible to the last bit.
    - #882 (matrices kept between calls by size only): by reading; nothing is kept here. #108 is 6.5 only. #109: order 1 only (a unit root is an error at order 2). #881: order 4, refused. #729: in the minimal system at every order, corrected as in I1. The other entries of "Perturbation at order 3 and above"
      (872 to 878, 959 to 969) are about other commands.
    - The strength at orders 2 and 3 simulates the moments with the model of **order 1** (simulated_moment_uncertainty.m sets `options_.order = 1`), beside the Jacobian of the moments of order 2 or 3. Reproduced.
    - MATLAB's `dCorr_y` has the derivatives of the variances on its diagonal (a value that identification doesn't use); zeros here.
    - With `order > 1` MATLAB sets `analytic_derivation = 0` before its check of the `steady_state_model` block, so that it stays in mode 0 where the block sets parameters (the NKM): wrong derivatives without a word. Reproduced, with a warning (as for `diffuse_filter` at order 1).
  - *Manual against code*: the manual says "It is only supported for the linear-quadratic approach at order=1" of `analytic_derivation_mode` (for `osr`); identification has modes 0, -1 and -2 at orders 2 and 3.
  - *Kernels to move*: `DerivedMatrix` and the equations of the derivatives of the decision rule (KOrderPerturbations), `DoublingPowers` (the doubling algorithm with one set of powers for many right-hand sides) and `derived_lyapunov` (LinearRationalExpectations).
  - *Lead's inspection (2026-12-29)*: the corrections read line by line (`corrected_derivs.m`, `corrected_order23.m`: exact text replacements of MATLAB's files); the three MATLAB scripts rerun into an
    empty folder: the 19 `.mat` files of order 2 equal in content; those of order 3 differ in the last digits (1e-13 and below for the compared quantities), in the measured movements, and in the
    quantities that rounding decides and the tests don't compare (`cond` of singular matrices, the sets of three mode -1 cases). **The two tests also pass on the regenerated fixtures** (441 + 41 and
    1058 + 448 + 12). With the delivered ones: the same counts with and without `--check-bounds=yes`, with each preprocessor; `params_derivs` 739 + 87 + 16, identification at order 1 2353 (one
    refusal check fewer: `order = 2` and `3` replaced by `order = 4`), the strength 3054 + 26, GMM and SMM, `mom_analytic`, `stoch_simul`, the unit-root moments, `varexo_det` at order 2 and IRF
    matching unchanged (the pruned state space they share was made generic). The fixtures of the two folders take 12.8 MB.
  - *Not done*: the figures at orders 2 and 3 are not compared (their code is that of order 1); the sample only at order 2 (4 draws); no medium-scale nonlinear model (the NKM is the largest:
    462 pruned states at order 3); `diffuse_filter` with `order > 1` not tested.
- **IRF matching (`matched_irfs`, `matched_irfs_weights`, `method_of_moments(mom_method = irf_matching)`)** (2026-12-28; agent's port,
  inspected by the lead: the four MATLAB scripts rerun by the lead give the committed inputs, fixtures, noise measurements and
  behaviour record; `test/parity/irf_matching`, 581 checks pass with both preprocessors, M4). Ported from matlab/+mom/run.m (the
  IRF-matching path), matched_irfs_blocks.m, objective_function.m, mode_compute_irf_matching.m and the files they call, in `src/mom/`;
  the priors, optimizers, Hessian, Laplace approximation and MCMC are those of `estimation`. Models: Dynare's own example (two
  estimations and an MCMC), Smets and Wouters (9 parameters, 120 IRFs), NKM without its constraint (8 parameters, 72 IRFs). The
  objective, error codes and IRFs at 1e-9; newrat and csminwel replayed at 1e-10 and the MCMC draws at 1e-10; Dynare.jl's own four
  searches with the measured-noise criterion, listed by cause (finite-difference optimizers; worst gap 0.47 of its bound; on NKM
  MATLAB's own end moves by 1.6e-3). GMM and SMM raise an error (a later step).
  Preprocessor:
  - `json_matched_irfs` (#450) repaired: the misplaced brace in `matched_irfs`, and in `matched_irfs_weights` the missing quote before the shocks. Both binaries.
  - The pinned build rejects one weight for several elements of `periods` ("not followed by the same number of elements"), which 7.2 accepts, and `hp_filter` in `method_of_moments`.
  - Both binaries: `estimated_params(overwrite)` is written in the JSON without the flag, so Dynare.jl adds the second block to the first (existing behaviour, not changed; the
    installed `rbc_irf_matching.mod` uses it, so it doesn't run as it is). `estimated_params_init(use_calibration)` is in the JSON; `method_of_moments` honours it, `estimation` still ignores it silently (not my file).
  - `occbin_constraints` is rejected with `method_of_moments`: the NKM test uses a copy of the model without the constraint.

  Known discrepancies (faults of Dynare 7.2, seen in MATLAB: `matlab_behaviour.txt`, `noise.csv`):
  - `display_comparison_moments_irfs.m` writes the names in the order of the block beside values in the order shocks, `varobs`, periods: wrong names whenever the two differ (also in Dynare's own example 1). Dynare.jl gives each value its own name. **Worth a report to Dynare.**
  - `matched_irfs_blocks.m` tests duplicate periods element by element (`irf_periods` instead of `IRF_PERIODS`), so the last value wins silently. Dynare.jl: MATLAB's intended error. Across two blocks the later value wins, as in MATLAB.
  - `order = 3` and `k_order_solver` stop with `Unrecognized field name "verbosity"` (pydynare #884, confirmed for IRF matching). Dynare.jl: error.
  - `GetPosteriorMeanVariance.m`: the recursion over the chains omits the difference between their means; Dynare.jl stores the covariance of `compute_mh_covariance_matrix.m`.
  - MATLAB ignores `burnin`, `penalized_estimator` and the other GMM/SMM options with IRF matching; Dynare.jl raises an error, as the brief asks.
  - At order 2 the objective is random in both (new shocks at every evaluation).
  By reading only, not run: `run.m` ends with `rmpath(options_mom_.irf_matching_file.path)`, a field that doesn't exist (should be `options_mom_.mom...`): an error at the end when the file is in another folder.
  pydynare #453 (bounds of the last correlation) has no effect here: `set_prior.m` already limits them to [-1, 1] (by reading).

  Manual against code: `irf_model_varobs` is periods × observed variables × shocks (the manual: observables × shocks × horizon); `verbose` results are in `oo_.mom.verbose.iter_<k>` (or `posterior_iter_<k>`), not prefixed `verbose_`; the columns
  of `M_.matched_irfs_weights` are variable, period, shock (the manual: variable, shock, period); "an arbitrary order" for IRF matching stops at 3; `use_pct` is documented, but the preprocessor's grammar doesn't have it; `NK_irf_matching_file.m` doesn't exist in the examples.
  `irf_matching_file` (a user's MATLAB file that transforms the IRFs) raises an error; the interface is the user's decision. A
  proposal: MATLAB calls `[irf, check] = f(irf, M_, options_mom_, ys)` with the array periods × all endogenous variables × shocks. In Dynare.jl a Julia function `f(irf, context) -> irf` (or `nothing` for a failure, code 182), named by the
  option and defined in a `.jl` file of that name beside the `.mod` file, would fit: the array has the same layout, and `context` gives the names, parameters and steady state. The call belongs in `irf_matching_objective` before the matched
  IRFs are picked. The objective now keeps only the observed variables and, at order 1, only the matched shocks: both would have to be all of them then. Until then: define the transformed variable in the model block. All of Dynare's CET tests need it.
  Not done or not checked:
  - GMM and SMM; the options listed as errors above; MATLAB's `_mode.mat` and `_mom_results.mat` are not written; no LaTeX.
  - The test-suite files (CET): all use an `irf_matching_file`, so none is in the tests. The slice sampler of the installed example's second estimation: replaced by the mode search and by the random walk.
  - On the Mac Pro (x86_64, Julia 1.13 and 1.10; the lead's runs of 2026-12-28): the replays of the searches hold at 1e-10 there too. Three things differ from the M4:
    - *A point on the edge of the Blanchard and Kahn conditions* (`rbc_ml`, point `near3`): `make_fixtures.m` keeps its points 1e-6 inside the bounds, which puts the first
      autoregressive root at 0.999999, the value of `qz_criterium`, so that the last bit of the eigenvalue decides. MATLAB counts it as explosive (code 3) on arm64 (the fixture)
      and on x86_64 (R2025b on the Mac Pro, the same script run in a temporary folder); Dynare.jl gives code 3 on arm64, finds the eigenvalue equal to the criterium and solves the
      model on x86_64 under Julia 1.13 (OpenBLAS 0.3.30), and under Julia 1.10 (OpenBLAS 0.3.23) LAPACK's `dgges` cannot reorder the decomposition (its error `n + 2`).
      The selection rule is the same as in Dynare's `mjdgges` (`αr² + αi² < criterium² β²`): only the rounding of the QZ step differs. `@test_broken` on x86_64.
    - *A failed generalized Schur decomposition is reported as code 8* ("NaN or Inf values in the derivatives of the model", `osr_failure` in `src/osr.jl`, which the objectives
      of `osr` and of IRF matching share) where MATLAB's `dyn_first_order_solver.m` gives code 2 ("mjdgges dll returned an error"). The penalty is the same (0.1) and the objective
      infinite in both; only the code and its message differ. Seen only at the point above under Julia 1.10. Not corrected yet.
    - *The end of Dynare.jl's own search of `rbc_bayes`*: on x86_64 under Julia 1.13 one standard deviation at the mode is 4.5e-6 from MATLAB's where MATLAB's own end moves by
      2.0e-7 (bound 2.0e-6): it fails the measured-noise criterion and is `@test_broken` there (6.7e-7 under Julia 1.10 on that machine, 9.3e-7 on the M4, within the bound; the
      mode, the value, `Q` and the Laplace approximation are within their bounds on the three set-ups).
    `im_close` of the test let an infinite value of MATLAB match any value of Dynare.jl (it hid the first case's finite objective): corrected, no other check changed.
  - `mh_tune_jscale` and `mcmc_jumping_covariance = prior_variance` run in the test but are not compared with MATLAB here; the MCMC and the mode search at order 2 have no test. Measurement errors in `estimated_params` don't change the IRFs and are not tested.
  - `mode_check` is not compared with MATLAB's grid values here (its grid function is tested in `estimation`'s tests). No timing was made.

## Known bugs found while porting (not yet fixed)

- (Fixed 2026-12-22) **The generated model functions belonged to the last `.mod` file run.**
  `DFunctions.SparseDynamicG1!`, ..., `steady_state!` are module globals, replaced by every run. A
  context kept from an earlier `.mod` file and used afterwards (likelihood, mode search, MCMC,
  smoothers, OccBin filters, `stoch_simul_core!`, perfect foresight, ...) evaluated the other
  model's functions: wrong numbers when the sizes matched, a `BoundsError` or
  `DimensionMismatch` otherwise. The parser now records a key in
  `context.workspaces[:model_functions]` (the model folder and a fingerprint of the generated
  sources), and `ensure_model_functions!(context)`, called first in every function that takes a
  context and evaluates the generated functions (38 functions), reloads the context's functions
  from the files when another model's are loaded (about 12 ns and no allocation when they are
  already loaded; the agent's measurement). It raises `ModelFunctionsError` when the files are
  gone, when they changed since the context was made (the `.mod` file was run again after an
  edit: run it again), or when a reload would happen inside a parallel region; the mode-search
  and MCMC entry points ensure once before copying the context, and the estimation code rethrows
  this error instead of turning it into a penalty. Not covered: context-free helpers called
  directly (`get_dynamic_jacobian!`, `DFunctions.*`, closures kept from another model), two
  different models evaluated concurrently from user tasks, and contexts without the key (built
  by hand, or saved before this change). Test: `test/test_model_functions_guard.jl` (SW2007, NKM
  and an AR(1) model in one session: 54 checks; with the guard switched off, 25 of them fail).
- (Fixed 2026-12-22) `get_endogenous(symboltable)` and the other generated
  `get_<symboltype>(symboltable)` functions (`src/symboltable.jl`) read the global
  `context.symboltable` instead of their argument: a kept context got the last model's variable
  names (`stoch_simul_core!` on SW2007 after NKM threw a `BoundsError`).

- (Fixed 2026-12-20) `calib_smoother` shock dating: was one period off; now MATLAB's dating.

- The repo's other estimation models can't check the posterior-mode default: `test/models/
  estimation`, `herbst_schorfheide/nk_est*` and `example5_est_c` have no data files in the repo,
  and all six `ls2003*.mod` (which have theirs) use the `prior` statement, which
  `src/DynareParser.jl` rejects ("Unrecognized statement prior", line 328; there is no handler on
  `main` either). `ls2003.mod` was run and fails at parse time.
- `test_sparsegrids.jl`: `sparsegridapproximation` fails inside NonlinearSolve with "No
  matching function wrapper was found!". `src/DynareParser.jl:285-290` reports it as
  "Unrecognized statement native", which hides the real error. See BASELINE.md, Error A.
- `src/filters/kalman/kalman.jl:275` uses `context.models[1].i_bckwrd_b`, but the `Model`
  field is `i_bkwrd_b`. It would throw `FieldError` if reached (by inspection, not run).
- LinearRationalExpectations (upstream 0.5.7 and the fork): on Julia 1.10.11,
  `test/linear_rational_expectations_test.jl:105` fails in 6 of 7 `Pkg.test()` runs
  (2 of 3 unmodified, 4 of 4 with the fix), with values around 1e155. Run directly, it
  passes 12 of 12 times on 1.10 (including `--check-bounds=yes`). On 1.12.5 it passes in
  6 of 6 direct runs and 5 of 5 `Pkg.test()` runs. This suggests a read of uninitialized memory
  somewhere in the first-order solution path. The test data is seeded. Not investigated.
- LinearRationalExpectations' original `extended_lyapd!` tests never call the function:
  random 5x5 matrices are almost never stable, and `det(AA)` is always 0 in the unit-root
  loop. The fork adds tests that do call it.
- **aarch64 / this machine:** Pardiso has no back end (no MKL on Apple silicon, Panua not
  installed). MKL_jll 2025.2, the version resolved here, only ships x86_64 Linux and Windows
  builds, so this applies to Intel Macs too. `ext/PardisoSolver.jl` used to throw at load,
  which stopped `Pkg.test()`. Fixed on branch `fix/pardiso-no-mkl`: the solver is created on
  first use, the extension always loads, and asking for Pardiso without MKL raises a clear
  error. Since the fix, `Pkg.test()` runs until the sparse-grid error (BASELINE.md, Error A).
  Pardiso's only caller is the `NLsolve` branch of `dynare_nonlinear_solvers`
  (`src/dynare_nonlinear_solvers.jl:34-37`). By inspection, that branch can't run anyway: it
  uses undefined `df` and `result`.

