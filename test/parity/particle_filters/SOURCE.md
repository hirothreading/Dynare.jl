# Where the files of this folder come from

- `nkm_states.inc`: `../occbin_nkm/NKM_common.inc` (Dynare 7.2's `tests/occbin/filter/NKM_common.inc`) without its constraint, as `../irf_matching/nkm_unconstrained.inc`, with one
  equation written in another way (its header says which and why).
- `sw_growth.inc`: `../sw2007/sw2007_common.inc` (Smets and Wouters, 2007; see that folder) with four measurement equations that are not linear (its header says which).
- `dsge.inc` and `dsge_data.csv`: the model, the estimated parameters and observations 801 to 850 of the data (`mysample.m`, the digits of the file) of `tests/particle/dsge_base2.mod`
  of Dynare 7.2's test suite (Copyright (C) Dynare Team, GPL-3 or later), taken from the copy in pydynare (`https://github.com/harry-jackson/pydynare`, commit `98b1b3b`,
  `tests/dynare_runs/7.2/particle/`). The initial standard deviations of the measurement errors are larger, and a macro variable leaves one observed variable.
- `nkm_missing.csv`: the first 40 observations of `../occbin_nkm/nkm_data.csv`, one of them taken out. `small.inc`, `small_data.csv` and everything else were written for this test.
- `values.csv`, `points.csv`, `messages.txt`, `draws.mat`, `kernels.mat`, `noise.csv`, `searches.csv`, `traces.csv`, `command_values.csv`, `command_names.txt`, `command_draws.mat`, `normals.csv`,
  `iterations.csv`, `chains.csv` and `matlab_behaviour.txt` are written by the MATLAB scripts.
