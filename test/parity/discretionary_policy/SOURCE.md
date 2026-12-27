# Source of the models

| File | Source |
| --- | --- |
| `dennis.mod` | Dynare's test suite, `tests/discretionary_policy/dennis_1.mod`, with macro switches (header of the file) |
| `NK_discretion_forward.mod`, `Gali_discretion.mod`, `Gali_2015_chapter_3.mod`, `Gali_2015_chapter_3_nonlinear.mod` | Dynare's `tests/discretionary_policy/`, same names; changes in the first lines of each file (`Gali_*`: by Johannes Pfeifer, GPL-3 or later) |
| `Gali_2008_chapter_5_discretion.mod`, `Gali_2015_chapter_5_discretion.mod` | `test/models/DSGE_mod/` (Johannes Pfeifer's DSGE_mod, GPL-3 or later; commit in `test/models/DSGE_mod/SOURCE.md`), changes in the first lines of each file |
| `instruments.mod`, `nonlinear.mod` | written for this folder |

The author's e-mail address is taken out of the headers of the copies.

The files of Dynare's test suite were read from their copies in pydynare (`https://github.com/harry-jackson/pydynare`,
commit `98b1b3b06eb9303a856349107fb8f7c5ec3d3abe`, `tests/dynare_runs/7.2/discretionary_policy/`). Dynare and pydynare: GPL-3 or
later. No result of pydynare is used: the fixtures come from MATLAB Dynare 7.2 (`make_fixtures.m`, `make_engine_fixtures.m`).
