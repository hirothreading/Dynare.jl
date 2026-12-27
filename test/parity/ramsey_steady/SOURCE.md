# Source of the models

| File | Source |
| --- | --- |
| `ramsey_ex.mod` | Dynare's test suite, `tests/optimal_policy/Ramsey/ramsey_ex.mod`, `ramsey_ex_initval.mod`, `ramsey_ex_initval_AR2.mod`, `ramsey_ex_aux.mod`, `ramsey_histval.mod`, merged into one file with macro switches (header of the file); the helper `find_c.m` is replaced by Newton steps written in the block |
| `neo_growth.mod` | Dynare's `tests/optimal_policy/neo_growth_ramsey.mod`, up to `steady` |
| `test1.mod` | Dynare's `tests/optimal_policy/RamseyConstraints/test1.mod`, up to the `ramsey_constraints` block |
| `nk_osr.mod` | `examples/optimal_policy/nk_ramsey_osr.mod` of the Dynare 7.2 installation, Ramsey case, with a correction of the block (header of the file) |
| `nk_ramsey.mod` | this repository's `test/models/nk_ramsey/nk_ramsey{,_1,_2,_3}.mod`, merged |
| `cgg_ramsey.mod` | this repository's `test/models/cgg/cgg_ramsey.mod`, with a `steady` command |
| `growth2.mod`, `nosol.mod` | written for this folder |

The files of Dynare's test suite were read from their copies in pydynare (`https://github.com/harry-jackson/pydynare`,
commit `98b1b3b06eb9303a856349107fb8f7c5ec3d3abe`, `tests/dynare_runs/7.2/optimal_policy/`). Dynare and pydynare:
GPL-3 or later. No result of pydynare is used: the fixtures come from MATLAB Dynare 7.2 (`make_fixtures.m`).
