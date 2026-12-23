# `shocks(overwrite)` and `mshocks(overwrite)`: MATLAB Dynare 7.2 reference fixtures

What several `shocks` blocks leave, with and without `overwrite`, and one downstream object per case.
MATLAB R2026a (26.1.0.3276743, Update 3), Dynare 7.2 (arm64, stock files: no OccBin, no MCMC, so
`../_common/use_stock_dynare72.m` is not needed), Apple M4 Mac mini, 2026-12-23; `./run_matlab.sh`
(about 1.5 minutes with MATLAB's start-up, measured 2026-12-23). Julia: `test_shocks_overwrite.jl`. Tolerance `|Julia - MATLAB| <= 1e-9
max(1, |MATLAB|)` for every number. Inputs of other folders: `../priors_shocks/ps_model.inc` (Smets and
Wouters (2007) without shocks blocks, lines 1-341 of `../sw2007/sw2007_common.inc`) and
`../sw2007/usmodel_data.csv`.

## What the 7.2 preprocessor writes

`shocks(overwrite);` (JSON: `"overwrite": true`) puts, at the top of the block, before its statements
(driver `.m`):

```
M_.det_shocks = struct([]);
M_.Sigma_e = zeros(nexo, nexo);
M_.Correlation_matrix = eye(nexo, nexo);
M_.H = zeros(nvarobs, nvarobs);
M_.Correlation_matrix_ME = eye(nvarobs, nvarobs);
```

also for a block with deterministic shocks only (it then resets the covariances too); a block without
measurement-error statements writes `M_.H = 0; M_.Correlation_matrix_ME = 1;` instead (1 x 1: MATLAB
treats `H = 0` as no measurement error; a later block that sets an entry grows them, so a later `corr`
of measurement errors would leave zeros on the diagonal of `Correlation_matrix_ME`; Dynare.jl keeps a
zero matrix and the identity of the size of `varobs`; cases `so_ow_partial`, `so_mccandless`, the
1 x 1 shape is recorded as `H_size`, `Correlation_matrix_ME_size`), and
`M_.sigma_e_is_diagonal = 1` after the statements unless the block has a `corr` or a covariance (then
0). A block without `overwrite` writes the flag only when it sets a `corr` or a covariance (0), so the
flag never goes back to 1 without `overwrite`. Inside a block the statements are written by type, not
in the order of the file: variances, standard deviations, covariances, correlations (a `corr` is
turned into a covariance with the variances at that point: a variance reset to 0 by `overwrite` gives a
covariance of 0 while `Correlation_matrix` keeps the correlation; a later block that sets the variance
doesn't rescale it). `mshocks(overwrite)` resets `M_.det_shocks` only. `shocks(surprise, overwrite)`:
the 7.2 driver replaces `M_.surprise_shocks`, but the 7.2 JSON has no `overwrite` member for surprise
shocks (checked 2026-12-23; the pinned preprocessor: 2026-12-19, `PORTING_STATUS.md`), so it needs a
preprocessor change: not done. `heteroskedastic_shocks` is not supported by Dynare.jl (an error).

`M_.sigma_e_is_diagonal` is read by `moments/conditional_variance_decomposition.m` only
(`sqrt(diag(Sigma_e))` when 1, `chol(Sigma_e)'` when 0); Dynare.jl tests `isdiag(Sigma_e)` instead.
They agree except for a singular diagonal `Sigma_e` with the flag 0 (MATLAB's `chol` fails): not
reached here (`so_ow_det` has a diagonal, positive definite `Sigma_e` with the flag 0).
`check_model.m` rejects covariances that imply a correlation above 1 in absolute value, for `Sigma_e`
and `H` ("The specified covariances for the measurement errors are not consistent with the variances
as they imply a correlation larger than +-1"); a first version of `so_ow` and `so_ow_det` hit it.
Dynare.jl has no such check (not changed here).

## Runs

| Run | What it covers |
|---|---|
| `so_noow` (`so_model.inc`) | small linear model, 3 shocks, `varobs y c`. Block 1: `stderr`, `var u = `, `corr e, u`, measurement errors on `y`, `c` with `corr y, c`, a deterministic shock on `e` in period 2. Block 2 **without** `overwrite`: `stderr` of the 3 shocks, covariance `var e, u = 0.0001` (replaces block 1's covariance; `Correlation_matrix` keeps 0.3), `stderr` of `c` |
| `so_ow` | the same block 2 **with** `overwrite`: the correlation, `H(y, y)`, `H(y, c)` and the deterministic shock are gone |
| `so_ow_det` | block 1, then `shocks(overwrite)` with a deterministic shock only (resets the covariances), then `shocks(overwrite)` with `var u = 0.01; corr e, u = 0.5;` (variance of `e` 0: covariance 0, correlation 0.5 kept), `stderr v`, `stderr c`, `var y, c = 0.0004`, then a block without overwrite setting `stderr e` (the covariance stays 0) and `stderr y` |
| `so_ow_partial` | block 1, then `shocks(overwrite); var e; stderr 0.02; end;` (the usual use: `u`, `v` at zero variance, no measurement error, no deterministic shock) |
| `so_mccandless` | a copy of `../../models/DSGE_mod/McCandless_2008/McCandless_2008_Chapter_9.mod` (the DSGE_mod model that uses `shocks(overwrite)`: `stderr eps_g`, `stoch_simul`, then `shocks(overwrite); var eps_lambda; stderr 0.01;`, `stoch_simul`), both `stoch_simul` without the variable list, `irf=0`, `nograph`, with a conditional variance decomposition; the fixture is the state after the second one |
| `so_mshocks` | block 1, then `mshocks(overwrite)` on `u`: the deterministic shock of block 1 is replaced, the covariances stay |
| `so_sw_noow`, `so_sw_ow` | Smets and Wouters (2007), 7 observables with measurement errors: block 1 = the block of `../priors_shocks/ps_me.mod` (`so_sw_block1.inc`), block 2 (`so_sw_block2.inc`) without / with `overwrite` (new standard deviations of the 7 shocks, `corr eb, eqs`, measurement errors on `dy`, `dc` only, `corr dy, dc`); `estimated_params` (`so_sw_estimated_params.inc`): `stderr ea`, `stderr eb`, `stderr dy`, `crhoa`, `crhob` |

`fixtures.csv` (`run,point,quantity,name,name2,value`): `M_.Sigma_e`, `M_.Correlation_matrix`, `M_.H`,
`M_.Correlation_matrix_ME` (every entry), `sigma_e_is_diagonal`, `det_shocks_nbr` and `det_shock` rows
(`name` the variable, `name2` `type:periods`); the small model also `oo_.var` and
`oo_.conditional_variance_decomposition` (steps 1 and 4) of
`stoch_simul(order=1, irf=0, conditional_variance_decomposition=[1 4])`; Smets and Wouters at the
calibration and at the initial values of `estimated_params` (`point`): the parameters, `Sigma_e` and `H`
after `set_all_parameters`, the `info` code and the log likelihood of `dsge_likelihood` with
`riccati_tol = -1` after `dynare_estimation_init` (as `../priors_shocks/make_fixtures.m`). Log likelihood
at the calibration: -2163.27 without overwrite, -2270.61 with it.

## The calibrated covariances of an estimation

Dynare.jl records `Sigma_e` and `Sigma_m` at the end of each `shocks` block
(`Work.calibrated_Sigma_e`, `calibrated_Sigma_m`); MATLAB reads `M_.Sigma_e` and `M_.H` when the
estimation starts (`check_for_calibrated_covariances.m`). With `overwrite` the reset happens before the
block's statements and the recording after them, so both still hold what the last block left, as
MATLAB. The test checks `calibrated_Sigma_e == Sigma_e` and `calibrated_Sigma_m == Sigma_m` after the
last block, and the likelihood at fixed parameters (which uses them) on Smets and Wouters.
