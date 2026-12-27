# Source of the models

| File | Source |
| --- | --- |
| `ramsey_ex.mod` | Dynare's test suite, `tests/optimal_policy/Ramsey/ramsey_ex.mod`, `ramsey_ex_initval.mod`, `ramsey_ex_initval_AR2.mod`, `ramsey_ex_aux.mod`, `ramsey_histval.mod` and `tests/deprecated/ramsey_ex.mod`, merged into one file with macro switches (header of the file), as `test/parity/ramsey_steady/ramsey_ex.mod`; the helper `find_c.m` is replaced by Newton steps written in the block |
| `det_nk.mod` | Dynare's `tests/optimal_policy/nk_ramsey_det.mod` |
| `det_growth.mod` | Dynare's `tests/optimal_policy/neo_growth_ramsey_foresight.mod` |
| `nk_osr.mod` | `examples/optimal_policy/nk_ramsey_osr.mod` of the Dynare 7.2 installation, Ramsey case |
| `lq.mod` | this repository's `test/models/cgg/cgg_ramsey.mod`, with macro switches |
| `Gali_2015_chapter_6_4.mod`, `Gali_2008_chapter_5_commitment.mod` | `test/models/DSGE_mod/` (Johannes Pfeifer's DSGE_mod, GPL-3 or later; commit in `test/models/DSGE_mod/SOURCE.md`), changes in the header of each file |
| `two_shocks.mod`, `no_state.mod` | written for this folder |

The files of Dynare's test suite were read from their copies in pydynare (`https://github.com/harry-jackson/pydynare`,
commit `98b1b3b06eb9303a856349107fb8f7c5ec3d3abe`, `tests/dynare_runs/7.2/`). Dynare and pydynare: GPL-3 or later. No result
of pydynare is used: the fixtures come from MATLAB Dynare 7.2 (`make_fixtures.m`).
