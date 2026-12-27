# Source of the models

The models are those of other parity folders, copied when the scripts and the test run: `../osr/osr_example.mod`,
`taylor_rule.mod`, `union_non_stationary.mod` (`../osr/SOURCE.md`), `../sw2007/sw2007_common.inc` with `usmodel_data.csv`
(`../sw2007/README.md`) and `../occbin_nkm/NKM_common.inc` with `nkm_data.csv` (`../occbin_nkm/README.md`).

The case `suite_algo_8` of `cases.txt` has the commands of `osr_obj_corr_algo_8.mod` of Dynare's test suite
(`tests/optimal_policy/OSR/`), whose model is that of `osr_example.mod`: the four `osr` commands with `irf = 0`, without the lines
that MATLAB runs (`options_.nograph`, `options_.nocorr`, the checks). It was read from its copy in pydynare
(`https://github.com/harry-jackson/pydynare`, commit `98b1b3b06eb9303a856349107fb8f7c5ec3d3abe`,
`tests/dynare_runs/7.2/optimal_policy/OSR/`; GPL-3 or later). No result of pydynare is used.
