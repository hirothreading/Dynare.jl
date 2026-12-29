# Where the files of this folder come from

- The models and the data are those of `../particle_filters` (its `SOURCE.md`), `../sw2007` and `../occbin_nkm`: `run_matlab.sh` and the test copy them. `nkm_online.inc` and `sw_online.inc` include
  `nkm.inc` and `sw.inc` of that folder and give the measurement errors larger standard deviations.
- `liu_west.inc`: `tests/particle/dsge_base_Liu_West.mod` of Dynare 7.2's test suite (Copyright (C) Dynare Team, GPL-3 or later), read in the copy of pydynare
  (`https://github.com/harry-jackson/pydynare`, commit `98b1b3b`, `tests/dynare_runs/7.2/particle/`): `../particle_filters/dsge.inc`, which has the same model, estimated parameters and data (observations 801 to
  850 of `mysample.m`), with that file's own initial values of the standard deviations of the measurement errors. Its `estimation` command is the case `liu_west_original` of `behaviour_cases.txt`, without its LaTeX
  output. `dsge_online.inc`: the same model and data with narrower priors.
- `values.csv`, `names.txt`, `clouds.mat`, `seeds.csv`, `edges.csv` and `matlab_behaviour.txt` are written by the MATLAB scripts. Everything else was written for this test.
