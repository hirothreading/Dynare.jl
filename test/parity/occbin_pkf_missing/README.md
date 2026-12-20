# Parity test: the OccBin PKF with missing observations

`nkm_pkf_missing.mod` is `nkm_pkf.mod` of `../occbin_nkm` with gaps in the data
(`nkm_data_missing.csv`, made from `../occbin_nkm/nkm_data.csv` by blanking 10 entries):
`yg` in periods 10–12, `inom` in periods 30, 31 and 45 (45 is inside the stretch where the ZLB
binds), `pi` in period 50, and all three in period 80.

## Task notes

MATLAB files (Dynare 7.2): `matlab/kalman/likelihood/missing_observations_kalman_filter.m`
(its OccBin branch passes the observed variables of each period, `data_index`, to
`occbin.kalman_update_engine`) and `+occbin/kalman_update_algo_1.m` (`F = Z(di,:) P Z(di,:)' +
H(di,di)`, and the likelihood term `length(di)*log(2*pi)`; nothing when `di` is empty). Dynare.jl's
port already used the per-period indices; the filter now builds them from the missing entries
of the data, instead of raising an error. The IVF with missing observations still raises one.

## Fixtures

`make_fixtures.m` (through `run_matlab.sh`, under a minute) checks that the gaps reach MATLAB's
filter as NaN at the intended entries, then records MATLAB's estimation objective
(`dsge_likelihood` with the PKF), its error code and the log likelihood at the prior mean, the
mode-file point and the 200 prior draws of `../occbin_nkm/pkf_branch_scan.csv`.

## Criteria and tolerances (set before the first comparison)

| Check | Tolerance |
|---|---|
| Log likelihood at the prior mean and the mode-file point | abs 1e-6 |
| Prior draws: failure (error 320) at the same draws | equal |
| Prior draws: log likelihood where both succeed | abs 1e-6, except at draws where MATLAB's own result is ill-conditioned without gaps (draws 7, 37 and 47 of `../occbin_nkm`), which are reported |

## Results

MATLAB Dynare 7.2 with MATLAB R2026a and Dynare.jl on Julia 1.12 (`--check-bounds=yes`), M4 Mac
mini, 2026-12-20. 5 of 5 checks pass (about 12 seconds).

- Prior mean and mode-file point: log likelihoods equal to 10 decimals (1557.0052715769 and
  1603.4843601197).
- Prior draws: both fail at the same 14 draws (error 320); at the other 183 regular draws the log
  likelihoods agree within 3.8e-7 (larger than without gaps, 1e-8, but within the tolerance).
  At the three ill-conditioned draws: 5.2e-5 (draw 7), 2.0e-6 (draw 37), 1.4e-7 (draw 47); the
  test marks them with one aggregate `@test_broken` (two exceed 1e-6), as
  `../occbin_nkm/test_occbin_pkf.jl` does for the same draws without gaps.

## Smoother fixtures

The PKF smoother of `nkm_pkf_missing.mod` with the missing observations, from MATLAB Dynare 7.2
(R2026a, Apple M4), 2026-12-20. Regenerate (about 1 minute; needs `../occbin_nkm`):

```
./run_matlab.sh make_smoother_fixtures
```

`nkm_pkf_missing_smoother.mod` (Dynare.jl can run it unchanged) is `nkm_pkf_missing.mod` with
`estimation(datafile='nkm_data_missing.csv', mode_file=nkm_pkf_missing_mode, mode_compute=0,
nobs=120, smoother, consider_all_endogenous, filter_step_ahead=[1:4], smoothed_state_uncertainty)`,
at the mode-file point of `../occbin_nkm/nkm_mode_file_point.csv`. The mode file
`nkm_pkf_missing_mode.mat` is written by the script (`xparam1`, `parameter_names`, `hh`, `fval`);
**`hh` is an identity placeholder and `fval` is 0**, not a Hessian and an objective value
(unused with `mode_compute=0` and no MCMC). The helper scripts are those of `../occbin_nkm`
(`run_matlab.sh` copies them).

Files, same layout as in `../occbin_pkf_me` (see its README for the columns of each):
`fixtures_smoother_pkf_missing.csv` (1.08 MB), `_regimes.csv`, `_trace.csv`, `_trace_regimes.csv`,
`_point.csv`, `smoother_checks.txt`. K-step steps 1 and 4; `State_uncertainty` diagonal only.

Result at the mode-file point: `error_flag` 0, `warning_flag` 0, `loop_counter` 1 (the loop did not
run), the realtime smoother converged, 28 binding periods in the final and in the realtime
history; the estimation command, the instrumented copy and the direct call are bit-identical.
The gaps reach the smoother as `NaN` at 10:yg 11:yg 12:yg 80:yg 30:inom 31:inom 45:inom 80:inom
50:pi 80:pi (period:variable), all three variables missing in period 80. The smoothed and updated
variables are finite in those periods (the smoother fills the gaps), and `FilteredVariablesKStepAhead`
is defined there as everywhere. Nothing differs structurally from the run without gaps: the
`SmoothedMeasurementErrors` of this model do not exist (no measurement errors).

I did not scan prior draws for this model (the loop branches are exercised in `../occbin_pkf_me`).
