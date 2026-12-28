# Source of the models

| File | Source |
| --- | --- |
| `cmp_a.mod`, `cmp_b.mod`, `cmp_compare.mod`, `cmp_ml.mod`, `cmp_data.mat` | pydynare (`https://github.com/harry-jackson/pydynare`), commit `98b1b3b06eb9303a856349107fb8f7c5ec3d3abe`, `tests/models/comparison/`; GPL-3 or later |
| `host.mod`, `cmp_nan.mod` | the model of `cmp_a.mod` without estimation; `cmp_b.mod` with a mode file |
| `sw_full.mod`, `sw_restricted.mod` | written for this test on `../sw2007/sw2007_common.inc` (Smets and Wouters 2007) |
| `nkm_linear.mod`, `nkm_occbin.mod` | written for this test on `../occbin_nkm/NKM_common.inc` (Dynare 7.2's `tests/occbin/filter/`) |

Changes to pydynare's files: without `posterior_function` and `prior_function` (`cmp_a.mod`), the `tex` option (`cmp_compare.mod`) and the
`model_comparison` command (`cmp_ml.mod`: it is in `cases.txt`). No result of pydynare is used: the fixtures come from MATLAB
Dynare 7.2 (`make_fixtures.m`).
