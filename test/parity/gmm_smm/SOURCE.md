# Where the files of this folder come from

Models and data of Dynare 7.2's test suite (`tests/estimation/method_of_moments/`, Copyright (C) 2020-2021 Dynare Team, GPL-3 or later; models adapted by Willi Mutschler),
taken from the copy in pydynare (`https://github.com/harry-jackson/pydynare`, commit `98b1b3b`, `tests/dynare_runs/7.2/estimation/method_of_moments/`):

- `ansch_common.inc`: the model of `AnScho/AnScho_GMM_estimParams1.mod` (An and Schorfheide, 2007), unchanged up to its `estimated_params` block;
  `ansch_moments.inc`: its `matched_moments` block, unchanged; `ansch_data.mat`: `AnScho/AnScho_MoM_data_2.mat`, unchanged. The `estimated_params` blocks
  of the `ansch_*.mod` files are those of `AnScho_GMM_estimParams1.mod` and `AnScho_GMM_estimParams2.mod`, except in `ansch_smm_search.mod`.
- `rbc_common.inc`: the model of `RBC/RBC_MoM_Andreasen.mod` (Andreasen, Fernandez-Villaverde and Rubio-Ramirez, 2018) up to its `shocks` block. One line is changed:
  hours in the steady state come from Newton's method written in the `steady_state_model` block, in the place of the MATLAB function `RBC_MoM_steady_helper.m`
  (`fsolve`). `rbc_gmm.mod`: its estimated parameters and moments. `rbc_data.mat`: `RBC/RBC_Andreasen_Data_2.mat`, unchanged.
- E-mail addresses were removed from the headers. The `AFVRR` tests need a MATLAB function for the steady state: none is here.

`sw_gmm.mod` uses `../sw2007/sw2007_common.inc` (see that folder); `sw_params.inc` and `nkm_unconstrained.inc` are copies of those of `../irf_matching` (NKM of Dynare 7.2
without its OccBin constraint). `sw_data.csv`, `nkm_data.csv`, `rbc_missing.csv` and `rbc_weights.mat` are written by `make_inputs.m`, `behaviour_data.csv` by
`make_behaviour.m`, and the other `.csv` and `.txt` files by the MATLAB scripts. Everything else was written for this test.
