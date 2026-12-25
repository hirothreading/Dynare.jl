# Notes on report 3 (not for posting)

- I used a new small model, not their `NKM.mod`: it needs no data or mode file, runs in seconds, and its forecast is known exactly.
- Run here: the four variants, stock and with `fix.patch`; and the extra check with an estimated steady state (end of `output_fixed.txt`; its file is not delivered, it is the reproducer with `xbar, 2, NORMAL_PDF, 2, 0.2;` added and the exact forecast computed for each saved draw).
- **The diff is against 7.2.** `master` has other variable names (`dr`, `oo_.histval`), so it does not apply there as it is.
- `loglinear` is not covered: with OccBin the fixed code adds nothing to the path. I did not check whether OccBin accepts `loglinear`. A maintainer may ask.
- The failing simulations are forced by a low `maxit`. I have no example that fails with the default of 30, and the report says that it is forced. In the second variant the last observation is 4, so that stock 7.2's simulation without shocks, which starts from the wrong state, converges and only the one with shocks fails.
- Not tested: measurement errors (`PointForecastME`), the inversion filter, two constraints, `prefilter`, observation trends.
- `oo_.PointForecast` is a mean over 20 random draws: its distance from the expected value is only indicative.
- Related open issue: #2048 (`oo_.steady_state` and `oo_.dr.ys` can contradict each other). In this loop the two differ across draws; the fix uses the one that `occbin.forecast` subtracts. A maintainer may prefer to pass the draw's `SteadyState` to `occbin.forecast` and add the same to the state.
- Issue #2049 (open) is about `error_flag` of `occbin.solver`, in the filter, not here.
- `run_fixed.sh` made the outputs (its last argument takes the `-D` options). It is for you, not for the issue.
