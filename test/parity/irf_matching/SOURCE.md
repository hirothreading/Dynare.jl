# Where the files of this folder come from

- `rbc_common.inc`: the model of `examples/estimation/rbc_irf_matching.mod` of MATLAB Dynare 7.2 (Copyright (C) 2016-17 Johannes Pfeifer,
  2024 Dynare Team, GPL-3 or later), unchanged up to its `varobs` statement, with one line added at the top. `rbc_ml.mod` and `rbc_bayes.mod` are
  its first two examples (the second with the mode search instead of the slice sampler); the third needs a MATLAB function that transforms the IRFs
  (`irf_matching_file`), which Dynare.jl can't run.
- `rbc_irf_matching_data.csv`: the data of that example, unchanged.
- `sw_irf.mod` uses `../sw2007/sw2007_common.inc` (see that folder). `nkm_unconstrained.inc` is `../occbin_nkm/NKM_common.inc` (Dynare 7.2's
  `tests/occbin/filter/NKM_common.inc`) without the OccBin constraint, which the preprocessor rejects with `method_of_moments`; its header says what was removed.
- The tests of IRF matching in Dynare's test suite (`tests/estimation/method_of_moments/CET`) all use an `irf_matching_file`: none is here.
- Everything else was written for this test; `rbc_data.inc`, `sw_data.inc`, `nkm_data.inc`, the `.csv` files of fixtures and `matlab_behaviour.txt` are
  written by the MATLAB scripts.
