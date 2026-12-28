# Where the files of this folder come from

- `simul_hybrid.mod`, `dsgevar_forward_calibrated_lambda.mod`, `dsgevar_forward_estimated_lambda.mod`: the three files of `tests/dsge-var/` of Dynare 7.2's
  test suite (Copyright (C) Dynare Team, GPL-3 or later), as macro-expanded in `tests/dynare_runs/7.2/dsge-var/` of
  `https://github.com/harry-jackson/pydynare` (commit `98b1b3b`, GPL-3 or later), unchanged. The model is close to Rabanal and Rubio-Ramirez (2005).
- `datarabanal_hybrid.csv`: the observed variables of the data that `simul_hybrid.mod` simulates (its `datarabanal_hybrid.m`), written by MATLAB (`make_inputs.m`).
- `sw_calibrated.mod`, `sw_estimated.mod`: written for this test; they include `../sw2007/sw2007_common.inc` and use `../sw2007/usmodel_data.csv` (see that folder).
- `growth.mod` and its data `growth_data.csv` (by `make_inputs.m`): written for this test.
- Everything else was written for this test; the fixtures (`fixtures_*`, `points_*`, `trace_*`, `normals_*`, `iterations_*`, `chains_*`, `irf_normals_*`) and
  `matlab_behaviour.txt` are written by the MATLAB scripts.
