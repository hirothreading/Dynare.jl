# Sources of the files of this folder

- `fs2000_het.inc`: the model of Dynare 7.2's test files `tests/estimation/heteroskedastic_shocks/fs2000_het*.mod`
  (Dynare Team, GPL-3 or later), without their commands, from the macro-expanded copy in pydynare
  (`tests/dynare_runs/7.2/estimation/heteroskedastic_shocks/fs2000_het.mod`, https://github.com/harry-jackson/pydynare,
  commit `98b1b3b`). The blocks of `fs2000_het.mod`, `_sample_restriction`, `_dates`, `_XFAIL` and `_XFAIL2` are in
  `cases.txt` (runs `ts_*`).
- `fsdat_simul.csv`: `gp_obs` and `gy_obs` of that test suite's `fsdat_simul.m` (same commit), digits unchanged;
  `fsdat_simul_dates.csv`: the same with the dates 1901Y, 1902Y, ... of `fs2000_het_dates.mod`.
- `usmodel_data_missing.csv`: `../sw2007/usmodel_data.csv` with `robs` missing in rows 100 to 104 and `dw` in row 80;
  `nkm_data_zlb_missing.csv`: `../occbin_nkm/nkm_data.csv` with `inom` missing in rows 43 to 47 and `yg` in row 12.
- `nkm_init.inc`: the values of `../occbin_nkm/nkm_mode_file_point.csv` as an `estimated_params_init` block.
- The other models and data are read from their folders: `../sw2007`, `../estimation_options2` (fs2000),
  `../fs2000_likelihood`, `../likelihood_filters` (`tr_common.inc`), `../occbin_nkm`, `../occbin_filter_options`.
