# Source of the models

| File | Source |
| --- | --- |
| `osr_example.mod` | Dynare's test suite, `tests/optimal_policy/OSR/osr_example_objective_correctness.mod`, the model part, with macro switches (header of the file). The commands of the suite's `osr_example_objective_correctness.mod` and `osr_obj_corr_algo_4.mod` are the cases `suite_correctness` and `suite_algo_4`; `osr_example_param_bounds.mod`: `bounds_*`. |
| `union_non_stationary.mod` | Dynare's `tests/optimal_policy/OSR/osr_example_obj_corr_non_stat_vars.mod`, down to `osr_params`; its command is the case `union_long` |
| `taylor_rule.mod` | Dynare's `tests/optimal_policy/OSR/OSR_planner_objective.mod` and the installed example `examples/optimal_policy/nk_ramsey_osr.mod` with `-DRamsey=0` (the same model; by Johannes Pfeifer, Copyright (C) 2019 Dynare Team, GPL-3 or later), with macro switches (header of the file); the commands are the cases `planner_suite` (with `opt_algo = 4` instead of 9 and without bounds) and `installed_example_algo_9` |

Changes in `suite_correctness` and `suite_algo_4`: `irf = 0`; the lines that MATLAB runs (`options_.nograph = 1;`, `options_.osr.tolf = 1e-20;`,
the checks) are left out, the second as the option `tolf`.

The files of Dynare's test suite were read from their copies in pydynare (`https://github.com/harry-jackson/pydynare`,
commit `98b1b3b06eb9303a856349107fb8f7c5ec3d3abe`, `tests/dynare_runs/7.2/optimal_policy/OSR/`). Dynare and pydynare: GPL-3 or
later. No result of pydynare is used: the fixtures come from MATLAB Dynare 7.2 (`make_fixtures.m`).
