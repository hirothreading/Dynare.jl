# Fifty-four draft bug reports about Dynare 7.2

Reports 1 to 4: faults found while porting estimation and the Kalman filters. Suggested order of posting:

1. `3_occbin_forecast_mcmc`: forecasts after an MCMC with OccBin constraints are wrong with `forecast=8` and stop the estimation with any other horizon. First, because it gives wrong numbers without a message in an ordinary use.
2. `2_diffuse_multivariate_Finf0`: four errors in the multivariate diffuse smoother (`kalman_algo=3`), in diffuse periods with `Finf = 0` or without observations.
3. `1_diffuse_univariate_N1`: `State_uncertainty` of the univariate diffuse smoother is wrong when `Finf = 0` in a diffuse period. A one-line fix; post it with or right after the previous one.
4. `4_kalman_steady_state_arm64`: the mex file `kalman_steady_state` of the macOS arm64 package cannot be loaded. A fault of the build, independent of the others.

In each folder: `REPORT.md` (the text to paste), the reproducer `.mod`, `output_stock.txt`, and `NOTES_FOR_THE_USER.md` (not for posting: read it first). Reports 1 to 3 also have `fix.patch`, `output_fixed.txt` and `run_fixed.sh`, the script of the two runs. Report 4 has `kalman_steady_state.m`, a stand-in for the mex file, and `output_with_stand_in_solver.txt`.

The runs used the text of the 7.2 release for every Dynare file. Eight of them, all the MATLAB files that the reports quote or that were locally modified, were compared with the tag `7.2` of the public repository: identical. `master` was read at commit `9da5031c` on 2026-12-25.

Reports 5 to 14: faults found while porting optimal policy, `osr` and the optimizers. Suggested order of posting, wrong results without a message first:

1. `11_ramsey_constraints_sign`: with a utility as the objective and two bounds, a simulation succeeds with the wrong bound binding.
2. `7_discretion_lagged_instrument`: wrong policy rule with one equation and several instruments (already in pydynare's list, #324: agree with its author who posts).
3. `6_planner_objective_shock_periods`: wrong conditional welfare after a deterministic shock over several periods.
4. `10_osr_unit_roots`: finite loss for a random walk, when there is a second one; with it the unreported start without solution (pydynare #90).
5. `9_discretion_sylvester_fallback`: the fallback solver solves another equation; the outcome (rule or info 62) can differ.
6. `14_cmaes_equalfunvals`: CMA-ES can stop at its first generation.
7. `5_ramsey_steady_order`: the Ramsey steady state fails for some orders of declaration (with it the missing `phi` in `nk_ramsey_osr.mod`).
8. `8_evaluate_after_discretion`: `evaluate_planner_objective` stops after `discretionary_policy` without `order=1`.
9. `12_simplex_zero_start`: endless loop.
10. `13_cmaes_equal_bounds`: endless loop (with it the two warnings that are not turned off).

Could be posted together: 6 and 8 (`evaluate_planner_objective.m`), 7 and 9 (`discretionary_policy_engine.m`), 13 and 14 (CMA-ES).

Each folder has `REPORT.md`, `output_stock.txt` and `NOTES_FOR_THE_USER.md`. The reproducers are `.mod` files or MATLAB scripts. Reports 5 to 10, 12 and 14 have `fix.patch`, `output_fixed.txt` and `run_fixed.sh`; report 10 also has `fix_initial_check.patch`. Reports 11 and 13 have no patch. The fixes were tested on the reproducers only, not on Dynare's test suite. `master` was not read for these ten.

Reports 15 to 54: faults found while porting the rest of the manual (identification, the method of moments, the nonlinear filters, `analytic_derivation`, DSGE-VAR, the samplers, perfect foresight). In each folder: `REPORT.md`, `output_stock.txt` and `NOTES_FOR_THE_USER.md` (read it first: what is not sure, and whether pydynare's `DYNARE_BUGS.md` has the fault). Where the fix is short there are `fix.patch`, `output_fixed.txt` and `run_fixed.sh`; reports 28, 37, 40, 44, 50 and 51 to 54 have none. "pyd" below: listed by pydynare with these numbers, so agree with its author who posts.

Suggested order of posting. First the wrong numbers without a message, in ordinary uses first:

1. `24_particle_filter_resampling` (pyd #377, #382, #386): likelihoods wrong by 15 to 90 log points with two documented options.
2. `27_probability2_one_observable` (pyd #385): the same with one observed variable, in three filters.
3. `22_smm_variance_factor` (pyd #454): standard errors and J test of SMM.
4. `30_osr_analytic_derivation`: another optimum with the option.
5. `20_analytic_derivatives_calibrated_covariance`: gradient of the likelihood and standard errors of GMM.
6. `21_mom_steady_state_parameter`: standard errors of GMM.
7. `36_dsge_var_sample_size`: the likelihood of every DSGE-VAR.
8. `19_identification_minimal_system` (pyd #729): the wrong verdict on identification, at order 1.
9. `17_order3_moments_derivatives` (pyd #879), `18_identification_order3_jacobians` (pyd #880, in part), `15_identification_order3_spectrum`, `16_dghuss_permutation`: identification and derivatives at order 3.
10. `32_controlled_paths_homotopy`: shocks that disappear.
11. `33_linear_singular_system`: a failure reported as a success.
12. `29_analytic_gradient_presample`, `31_identification_strength`.
13. `34_irf_matching_names`: a table with the wrong names.
14. `38_posterior_variance_chains`, `35_smm_bounded_measurement_errors` (pyd #452), `25_nonlinear_filters_correlated_errors`, `26_particle_filter_pruning_order3`.
15. `37_derivatives_numerical_steady_state`, `23_numgrad5`, `39_mode_check_penalized`, `49_sylvester3` (pyd #101): small, or in rare uses.
16. `28_shock_paths_json_lags`: the preprocessor's JSON, for programs that read it.

Then the stops and the endless loops:

17. `43_mom_order3` (pyd #884, in part): order 3 can't be used at all in the method of moments.
18. `42_slice_sampler`, `41_identification_prior_range_loop`: endless loops.
19. `45_identification_small_models` (pyd #111, #112, #410, #868, #979; its case 4 gives a wrong answer), `40_identification_monte_carlo` (pyd #106, #826, #978, #981).
20. `46_controlled_paths_errors` (pyd #160, #161, #967), `47_shock_paths_two_blocks`.
21. `48_estimation_restart` (pyd #363, #472), `44_analytic_derivation_stops`.
22. `50_preprocessor_julia_params_derivs`.

Last the manual, one report per area: `51_manual_identification`, `52_manual_method_of_moments`, `53_manual_estimation`, `54_manual_perfect_foresight`.

Could be posted together: 15 to 18 (order 3); 24 to 27 (nonlinear filters); 20, 29 and 44 (`analytic_derivation`); 21, 22, 35, 39 and 43 (`+mom`); 19, 31, 40, 41 and 45 (`+identification`); 32, 33, 46 and 47 (perfect foresight); 28 and 50 (preprocessor).

The runs of reports 15 to 54 used the files of the 7.2 release (the install has local patches in three files; the original ones ran). The fixes were tested on the reproducers only, not on Dynare's test suite. `master` and the issue tracker were not read. The text about pydynare comes from commit `98b1b3b`.

None of the fifty-four has been posted.
