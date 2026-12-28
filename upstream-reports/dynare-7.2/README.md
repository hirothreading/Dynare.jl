# Fourteen draft bug reports about Dynare 7.2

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

None of the fourteen has been posted.
