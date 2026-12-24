# The option `noprint` from one command to the next: MATLAB Dynare 7.2 parity

In MATLAB `options_.noprint` is global (false at the start: `default_option_values.m`): once a command sets it, every later command
sees it, until `print` or a line `options_.noprint = false;` sets it back. Dynare.jl: `persistent_noprint!`, `current_noprint`,
`set_noprint!` (`src/small_commands.jl`), stored in `context.workspaces[:noprint]`.

| | MATLAB Dynare 7.2 | Dynare.jl |
|---|---|---|
| Commands that set it | `steady`, `check`, `stoch_simul`, `simul`, `perfect_foresight_solver`, `perfect_foresight_with_expectation_errors_solver`, `osr`, `ramsey_policy`, `discretionary_policy`, `heterogeneity_simulate` (`noprint`; `print` for all but `steady` and `check`) | the first six (the others are not supported), and `options_.noprint = ...;` |
| Commands whose output it removes | the tables of `steady`, `check`, `stoch_simul` (`dyntable.m`, `disp_th_moments.m`, `disp_moments.m`), the messages of the perfect foresight solvers, the tables of the MCMC diagnostics (`mcmc_diagnostics.m`), of `moments_varendo`, `model_comparison`, `evaluate_planner_objective` | the same where Dynare.jl prints the table (it prints none for `moments_varendo`; it has no `model_comparison`, `evaluate_planner_objective`) |
| Errors it silences (`print_info.m`) | `steady`, `stoch_simul`, `estimation` (starting values), `extended_path`, the smoothers | only the smoother's singular forecast error variance (`univariate_smoother_needed`) |

The JSON of the preprocessor has `"noprint": true` for `noprint` and `"noprint": false` for `print`.

## Known difference (`@test_broken`)

`error_steady_noprint`, `error_stoch_simul_noprint`, `error_estimation_noprint`: with `noprint` MATLAB raises no error when the steady state
isn't found or the Blanchard-Kahn conditions fail (`print_info.m` does nothing); the command returns without results and the run goes
on. Dynare.jl raises the error, as it did with the command's own `noprint`.

## Files

`cases.txt` (one `.mod` file per case: Smets and Wouters (2007), `../prior_bounds/pb_model.inc`, or its own model), `shocks.inc`,
`make_fixtures.m`, `run_matlab.sh`, `fixtures.csv` (`case,index,command,quantity,value`: per command, whether the line that its output
always has is there, and `options_.noprint` after it; per case, how the run ends and the number of commands passed),
`test_noprint.jl`. The comparisons are exact.

## How it was run

`./run_matlab.sh`: MATLAB R2026a, Dynare 7.2 (arm64), stock files (`../_common/use_stock_dynare72.m`), Apple M4 Mac mini, 2026-12-24.
