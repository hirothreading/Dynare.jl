# Four draft bug reports about Dynare 7.2

Suggested order of posting:

1. `3_occbin_forecast_mcmc`: forecasts after an MCMC with OccBin constraints are wrong with `forecast=8` and stop the estimation with any other horizon. First, because it gives wrong numbers without a message in an ordinary use.
2. `2_diffuse_multivariate_Finf0`: four errors in the multivariate diffuse smoother (`kalman_algo=3`), in diffuse periods with `Finf = 0` or without observations.
3. `1_diffuse_univariate_N1`: `State_uncertainty` of the univariate diffuse smoother is wrong when `Finf = 0` in a diffuse period. A one-line fix; post it with or right after the previous one.
4. `4_kalman_steady_state_arm64`: the mex file `kalman_steady_state` of the macOS arm64 package cannot be loaded. A fault of the build, independent of the others.

In each folder: `REPORT.md` (the text to paste), the reproducer `.mod`, `output_stock.txt`, and `NOTES_FOR_THE_USER.md` (not for posting: read it first). Reports 1 to 3 also have `fix.patch`, `output_fixed.txt` and `run_fixed.sh`, the script of the two runs. Report 4 has `kalman_steady_state.m`, a stand-in for the mex file, and `output_with_stand_in_solver.txt`.

The runs used the text of the 7.2 release for every Dynare file. Eight of them, all the MATLAB files that the reports quote or that were locally modified, were compared with the tag `7.2` of the public repository: identical. `master` was read at commit `9da5031c` on 2026-12-25.
