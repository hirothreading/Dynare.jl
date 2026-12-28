# Parity test: `heteroskedastic_shocks` and `heteroskedastic_filter`

Standard errors of the shocks that change from one period to the next, in the Kalman filters and smoothers. Reference: stock
MATLAB Dynare 7.2 (`matlab/kalman/get_Qvec_heteroskedastic_filter.m`, `matlab/estimation/dynare_estimation_init.m`,
`dsge_likelihood.m`, `matlab/kalman/DsgeSmoother.m` and the filters they call).

| File | What it is |
| --- | --- |
| `cases.txt` | the runs: model files, block, commands; read by the MATLAB script and by the test, which write the same `.mod` files |
| `make_fixtures.m`, `run_matlab.sh` | the MATLAB script and its runner (about five minutes; `ONLY=run1,run2` for some runs) |
| `fixtures_values.csv`, `fixtures_info.csv` | what MATLAB gives (Mac mini, MACA64; versions in the headers) |
| `test_heteroskedastic.jl` | the test (`HET_ONLY=run1,run2` for some runs) |
| `SOURCE.md` | where the models and data come from |

**What is compared**, at `1e-9 * max(1, |MATLAB|)`:

- the log likelihood and its terms by period, at two points, with `kalman_algo` 0 to 4, `lik_init` 1 to 5, `presample`,
  without the switch to the univariate filters; the filter must never switch to the steady-state filter;
- the smoother of the last command: smoothed, updated and filtered variables, shocks, measurement errors, k-step ahead
  forecasts, their variances and decomposition, the state uncertainty; the forecast; `shock_decomposition`;
- MATLAB's error messages (`ts_het_xfail`, `ts_het_xfail2`, `ts_het_frequency`, `cs_singular_ka0`);
- the posterior mode (`mode_*`): the posterior density at MATLAB's mode at the tolerance above, and the value that Dynare.jl's
  own search (csminwel) reaches, within the 1e-6 of the free runs of `../newrat`.

**The runs**: Smets and Wouters (2007) (`sw_*`, `cs_*`, `sd_sw`, `mode_sw`), fs2000 with correlated shocks (`fs_*`), the test
suite's fs2000 with a shock that only the block switches on (`ts_*`), the model with a unit root of `../likelihood_filters`
(`tr_*`: diffuse periods), NKM with OccBin (`nkm_*`: the piecewise Kalman filter and its smoother, also with a unit root; the
inversion filter ignores the block).

**Listed by cause**: the piecewise Kalman filter with `lik_init = 2` is ill conditioned (`../occbin_filter_options/README.md`):
those points use the criterion of `../measured_noise.jl`, with MATLAB's movement measured by `make_fixtures.m` (rows
`loglik_move`, `dlik_move`). So is the smoother at the calibration of Smets and Wouters (2007) (`cs_sw`, `sd_sw`, rows
`<object>_move`): MATLAB's smoothed capital stock moves by 4.7e-8 when the parameters move by 1e-13.

**Not MATLAB's numbers**: with `smoother_redux` (run `sw_redux`), `missing_DiffuseKalmanSmootherH1_Z.m` takes the covariance
matrix of period 1 for the updated shocks and the state uncertainty of every period. The updated variables and the uncertainty
of that run are compared with MATLAB's run without the option (`sw_noredux`).

**`lik_init = 4`**: MATLAB on Apple silicon has no solver of the Riccati equation and takes `lik_init = 1`
(`../lik_init45/README.md`); the test sets `set_riccati_solver!(context, false)`.

**Preprocessor**: dates in `periods` need a 7.2 binary (`ts_het_dates`, `ts_het_undated`, `ts_het_frequency`); with the pinned one
the test checks its error message.

**Dated data**: `fsdat_simul_dates.csv` has Dynare's dates (`1901Y`), which Dynare.jl's CSV reader doesn't parse (it takes `1901`,
and `1950-Q1` for Dynare's `1950Q1`); the test rewrites them in its copy.
