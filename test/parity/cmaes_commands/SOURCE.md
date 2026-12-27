# Source of the models

| File | Source |
| --- | --- |
| `nk_ramsey_osr.mod` | the example installed with Dynare 7.2, `examples/optimal_policy/nk_ramsey_osr.mod` (by Johannes Pfeifer, Copyright (C) 2019 Dynare Team, GPL-3 or later), without the line of its header that has an e-mail address; run with `-DRamsey=0` |
| `osr_example_param_bounds.mod` | Dynare's test suite, `tests/optimal_policy/OSR/osr_example_param_bounds.mod`, unchanged, from its copy in pydynare |
| `sw_open.mod` | written for this test; the model is `../sw2007/sw2007_common.inc` |

The others are those of `../osr` (`osr_example.mod`, `taylor_rule.mod`), `../simplex` (`sw_four.mod`, `sw_few.mod`, `nkm.mod`), `../sw2007` and
`../occbin_nkm`, copied when the script and the test run (see their `SOURCE.md` or `README.md`).

The case `suite_algo_9` has the commands of the suite's `tests/optimal_policy/OSR/osr_obj_corr_algo_9.mod` with `irf = 0`, without the lines that
MATLAB runs (`options_.nograph`, `options_.nocorr`, the checks); its model is that of `../osr/osr_example.mod`.

The files of the test suite were read from their copies in pydynare (`https://github.com/harry-jackson/pydynare`, commit
`98b1b3b06eb9303a856349107fb8f7c5ec3d3abe`, `tests/dynare_runs/7.2/optimal_policy/OSR/`; GPL-3 or later). No result of pydynare is used.
