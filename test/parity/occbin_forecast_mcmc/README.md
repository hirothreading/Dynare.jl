# Parity test: forecasts per posterior draw with OccBin constraints

`estimation(..., mh_replic > 0, forecast = h)` on a model with OccBin constraints: at each posterior
draw, the piecewise-linear forecast from the draw's last smoothed state, without shocks
(`oo_.MeanForecast`), with one draw of shocks (`oo_.PointForecast`) and, with measurement errors, that
path plus one draw of them (`oo_.PointForecastME`); then their posterior statistics.

- Ported from: `matlab/estimation/prior_posterior_statistics_core.m` (OccBin branch of `if horizon`),
  `matlab/+occbin/forecast.m`, `matlab/estimation/pm3.m` (Dynare 7.2, Dynare Team, GPL-3+).
- Dynare.jl: `occbin_posterior_draw_forecasts!` in `src/estimation/posterior_smoother.jl`.
- Test: `test_occbin_forecast_mcmc.jl`. Tolerance `|Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)`.
- Reference: MATLAB Dynare 7.2 (stock files), R2026a, M4 Mac mini (MACA64), **with the corrections
  below**. Regenerate with `./run_matlab.sh` (10 to 20 minutes).
- Model: Dynare 7.2's NKM (`../occbin_nkm`), `nkm_forecast_mcmc.mod`.

## What stock Dynare 7.2 does

Three bugs, all in the caller, `prior_posterior_statistics_core.m` (found by reading, established by
runs: `checks.txt`, `stock_<case>.csv`):

1. The horizon given to `occbin.forecast` is the constant 8. With `forecast` other than 8 the
   estimation stops after the MCMC: "Arrays have incompatible sizes for this operation."
2. `M_.endo_histval` is the last smoothed state as a deviation from the steady state, but
   `occbin.forecast` expects levels and subtracts the steady state (`endo_init = M_.endo_histval(:,1)
   - endo_steady_state`). The simulation starts far away from the last smoothed state, and the
   constraint binds in regimes that have nothing to do with it.
3. `occbin.forecast` returns levels (`occbin.solver` adds the steady state), and the caller adds the
   steady state again.

The stored forecast is, to rounding, the steady state plus the path that starts at the deviation less
the steady state (`checks.txt`): the bugs 2 and 3 explain all of the difference. When a
forecast simulation fails, the estimation stops (`checks.txt`, last two lines: without and with shocks).

## Corrections

`make_fixtures.m` applies them at run time to a copy of `prior_posterior_statistics_core.m` in the
temporary folder (`../_common/use_replaced_dynare72.m`: exact text, each found exactly once; nothing
is written under the install). `+occbin/forecast.m` is not corrected.

| Text | Replaced by | Why |
| --- | --- | --- |
| `occbin.forecast(..., 8)`, both calls | `occbin.forecast(..., horizon)` | bug 1; `horizon` is `options_.forecast`, used by every other line of the block |
| `M_.endo_histval=yyyy(oo_.dr.inv_order_var);` | `... +oo_.steady_state;` | bug 2; `oo_.steady_state` is what `occbin.forecast` subtracts |
| `yf = yf+repmat(SteadyState',...)`, and `yf1` | the same, only without OccBin | bug 3 |

`checks.txt` compares the corrected forecasts with direct calls of `occbin.solver` from the last
smoothed state of each draw. Both runs (stock and corrected) have the same parameter and shock draws
(asserted by the script). The copies also record, without changing a result, the parameter draws, the
normal draws and the regime of the last smoothed period.

## Cases (10 parameter draws of a short MCMC each)

| Case | nobs | forecast | |
| --- | --- | --- | --- |
| `p8` | 120 | 8 | piecewise Kalman smoother; the constraint doesn't bind at the end |
| `b8`, `b12` | 60 | 8, 12 | the constraint binds in the last smoothed period |
| `i8`, `i5` | 60 | 8, 5 | inversion filter (likelihood and smoother); it binds |
| `m8` | 60 | 8 | calibrated measurement errors; shocks with other variances than 1 and a correlation |
| `l8` | 60 | 8 | `lik_init = 2` |

The test checks that where the constraint binds the forecast isn't the linear one, and that it is
where it doesn't. The posterior means of stock 7.2 are compared as `@test_broken`; for the horizons
where it stops, the test checks the recorded error text.

A failing simulation (not compared: MATLAB stops): Dynare.jl leaves the draw out of the statistics of
the forecasts, with a message, and keeps it in those of the smoother.
No draw of shocks that makes NKM's simulation fail was found, so the test provokes the failure by
replacing the constraint function for one marked simulation.

Not covered: `smoothed_state_uncertainty` (random initial states; the forecast starts from the last
smoothed state in the same way), `lik_init` 3 (`diffuse_filter`), 4 and 5, `presample`, two constraints (the OccBin smoother refuses them).
