# Source of the models

`sw_four.mod` and `sw_uniform.mod` are those of `../slice_sampler`: Smets and Wouters (2007), `../sw2007/sw2007_common.inc` with `usmodel_data.csv` (`../sw2007/README.md`), with
four estimated parameters, with their own priors and with uniform ones. `sw_full.mod` is the same model with its 36 estimated parameters, unchanged. `nkm_ivf.mod` and, with narrower priors, `nkm_pkf.mod` use
`../occbin_nkm/NKM_common.inc` with `nkm_data.csv` (`../occbin_nkm/README.md`); `nkm_linear.mod` uses `../gmm_smm/nkm_unconstrained.inc`, the same model without its
constraint. The shared files are copied when the script and the test run.
