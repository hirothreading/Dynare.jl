# Source of the models

`sw_four.mod` is `../simplex/sw_four.mod`: Smets and Wouters (2007), `../sw2007/sw2007_common.inc` with `usmodel_data.csv` (`../sw2007/README.md`), with four
estimated parameters. `sw_uniform.mod`, `sw_bound.mod` and `sw_bad.mod` are the same with other priors or bounds, written for this
test. `nkm_pkf.mod` and `nkm_ivf.mod` use `../occbin_nkm/NKM_common.inc` with `nkm_data.csv` (`../occbin_nkm/README.md`). The shared files are copied when
the script and the test run.
