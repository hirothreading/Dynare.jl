# Source of the models

| File | Source |
| --- | --- |
| `NKM_3_back.mod`, `NKM_3_forward.mod`, `bkk.mod` | Dynare 7.2's test suite, `tests/model_info/` |
| `example2_block_model_diag.mod` | Dynare 7.2's test suite, `tests/model_diagnostics/` |
| `example2_block_start.mod` | the same, with the steady state as initial values (note in the file) and without `steady` |
| `absent`, `basic` (with `base.inc`), `hessian_inf`, `inf_jacobian`, `md_inf_ss`, `md_occbin_exo`, `md_redundant`, `mi_aux`, `mi_static_only`, `ramsey`, `ss_model`, `unit_root` | pydynare, `tests/models/report_display/` |
| the other `md_*` and `mi_*` | pydynare, `tests/models/coverage_top_display/` |
| `complex_jacobian`, `diff_lags_leads`, `diff_lead`, `inf_exo`, `inf_exo_lag`, `nan_jacobian`, `no_steady_state`, `ramsey_inf`, `static_dynamic`, `trends`, `undefined_parameter`, `wrong_ss`, `zero_coefficient` | written for this folder |
| `sw2007.mod`, `nkm.mod` | one line: the model of `../sw2007/sw2007_common.inc` (Smets and Wouters 2007) and of `../occbin_nkm/NKM_common.inc` (Dynare 7.2's `NKM.mod`), copied by the scripts |

The files of Dynare's test suite and of pydynare were read from pydynare (`https://github.com/harry-jackson/pydynare`, commit
`98b1b3b06eb9303a856349107fb8f7c5ec3d3abe`; the test suite's copies are in `tests/dynare_runs/7.2/`). The commands under test, the
`mark.inc` lines, `resid` and `check` were removed: `cases.txt` gives the commands. Dynare and pydynare: GPL-3 or later. No result of
pydynare is used: the fixtures come from MATLAB Dynare 7.2 (`make_fixtures.m`).
