# Source of the models

| File | Source |
| --- | --- |
| `zlb.mod` | Dynare's `tests/optimal_policy/RamseyConstraints/test1.mod` with macro switches; `C=1, S=3` is the original without `rplot`; `C=0, MCP=1` is Dynare's `tests/lmmcp/MCP_ramsey.mod` (without `rplot`) |
| `nk.mod` | written for this folder; the equations are those of Dynare's `tests/optimal_policy/nk_ramsey_det.mod` with a preference shock |
| `growth.mod` | written for this folder, from Dynare's `tests/optimal_policy/neo_growth_ramsey_foresight.mod` (Copyright (C) 2021 Dynare Team) with investment as a variable |
| `backward.mod`, `forward.mod` | Dynare's `tests/lmmcp/purely_backward.mod` and `purely_forward.mod`, without `check` and the lines after the solver |
| `cross.mod` | written for this folder |

The files of Dynare's test suite were read from their copies in pydynare (`https://github.com/harry-jackson/pydynare`,
commit `98b1b3b06eb9303a856349107fb8f7c5ec3d3abe`, `tests/dynare_runs/7.2/`). The complex bounds `C=12` and `C=13` are those of
pydynare's `tests/models/complex_statements/cx_ramsey_constraints{,_ub}.mod`. Dynare and pydynare: GPL-3 or later. No result
of pydynare is used: the fixtures come from MATLAB Dynare 7.2 (`make_fixtures.m`).
