# `initial_estimation_checks.m`, and the likelihood at an indefinite covariance matrix: MATLAB Dynare 7.2 parity

Dynare.jl: `src/estimation/initial_estimation_checks.jl`, `initial_estimation_checks` (`estimation.jl`),
`filter_loglikelihood!` (`likelihood.jl`), `src/occbin/pkf.jl`, `src/occbin/ivf.jl`, and KalmanFilterTools'
`kalman_likelihood` (`indefinite_F`). MATLAB sources (Dynare 7.2): `estimation/initial_estimation_checks.m`,
`estimation/get_matrix_entries_for_psd_check.m`, `utilities/estimation/check_prior_stderr_corr_skew.m`,
`utilities/estimation/check_steady_state_changes_parameters.m`, `test_for_deep_parameters_calibration.m`,
`estimation/dsge_likelihood.m`, `kalman/likelihood/kalman_filter.m`, `kalman_filter_ss.m`,
`missing_observations_kalman_filter.m`, `univariate_kalman_filter.m`, `+occbin/kalman_update_algo_1.m`,
`+occbin/kalman_update_engine.m`, `+occbin/IVF_posterior.m`.

## When MATLAB's likelihood is complex, and when it is real

- The multivariate filters never test whether the forecast error variance `F` of a period is positive
  definite. A period is refused only if `rcond(F) < kalman_tol` and then a variance is below `kalman_tol` or
  the rescaled `F` is badly conditioned too: the filter stops with `LIK = Inf`, whatever came before, and
  the univariate filter runs from the start (or info 50 if that switch is off). Otherwise the density is
  `log(det(F)) + v'*inv(F)*v` and the filter goes on with `inv(F)`, in real arithmetic.
- With an odd number of negative eigenvalues of `F`, `det(F) < 0` and `log(det(F))` has the imaginary part
  π. With an even number it is real, and so is the density: MATLAB returns an ordinary number (info 0).
- `dsge_likelihood.m` tests the sum over the periods after the presample: NaN (45), then an imaginary part
  (46, penalty 0.1, "Likelihood is a complex number"), then Inf (50). Each period with `det(F) < 0` adds
  π/2, always with the same sign: the likelihood is complex if and only if there is such a period after the presample.
  After the switch to the steady-state filter every period has the last `log(det(F))`.
- So with missing observations the outcome can change either way: `F` has only the rows observed in the
  period, and the number of its negative eigenvalues changes with them.
- The univariate filter (`kalman_algo = 2`, or after the switch) is never complex: a negative variance of an
  observation gives NaN (45) in the full filter; the steady-state one skips it.
- Diffuse filter (`kalman_filter_d.m`, `missing_observations_kalman_filter_d.m`, part e): in a diffuse period with `Finf`
  nonsingular the density is `log(det(Finf))`, real whatever `Sigma_e` and `H` are. Only where `Finf = 0` does it take
  `log(det(Fstar))`, complex if the determinant is negative; that needs missing observations (the nonstationary variables
  unobserved in a diffuse period: without missing observations the loop ends when `Z*Pinf*Z' = 0`). The state stays real and the filters
  of the later periods follow the rules above; the likelihood is complex (46) if such a diffuse period, or a later one, is
  after the presample. If `Finf` is singular but not zero, or `rcond(Fstar) < kalman_tol`, the univariate diffuse filter runs from the
  start: a negative variance gives NaN (45) in it; otherwise the later periods still use the multivariate filter (46 possible).
- OccBin, piecewise Kalman filter: the same mechanism in each period's update (info 46). Its comparisons
  of the likelihoods of several regimes use the real parts, MATLAB's `min` the absolute values. Inversion
  filter: `log(det(Sigma_e))` (of the observed variables' shocks in each period, with missing
  observations): info 300, penalty 1000, tested after Inf (301) and NaN (302).

## Files

| File | What it is |
|---|---|
| `cases_checks.txt` | Part a: one `.mod` file per case. |
| `cases_indefinite.txt` | Part b: the shocks block of each case, for `../covariance_checks/cc_model.inc`. |
| `cases_occbin.txt` | Part c: the shocks block of each case, for `../occbin_nkm/NKM_common.inc`. |
| `cases_diffuse.txt` | Part e: the varobs and shocks blocks of each case, for `../covariance_checks/cc_diffuse.inc` (two random walks, two stationary variables). |
| `iec_two_shocks.inc`, `iec_occbin.inc` | The small model with two shocks; with an occasionally binding constraint and a zero steady state. |
| `make_fixtures.m`, `run_matlab.sh` | The MATLAB script and its launcher (`PART=a`, `b`, `c`, `d` or `e` runs one part). |
| `iec_data_*.csv`, `iec_nkm_missing.csv` | `../covariance_checks/cc_data.csv` and `../occbin_nkm/nkm_data.csv` with observations blanked by the script: `first` (`k` in the first period only), `missing` (scattered, none after period 60), `early` (`y` in the first four periods only). |
| `fixtures_checks.csv` | Part a: `case,quantity,text` (`status`, `message`, each `warning`, the lines `printed` by the checks). |
| `fixtures_indefinite.csv`, `fixtures_occbin.csv` | Parts b, c: `case,data,setting,quantity,value,text`. |
| `fixtures_kalman_algo.csv` | Part d: `kalman_algo,smoother,quantity,name,period,value`. |
| `iec_data_diffuse_*.csv` | Part e: `../covariance_checks/ccs_diffuse.csv` with the random walks first observed in period 3, alone (`start`), and `y` never after period 2 (`early`). |
| `fixtures_diffuse.csv` | Part e, as `fixtures_indefinite.csv`. |
| `test_initial_estimation_checks.jl` | The Julia test, parts a to d. |
| `test_indefinite_diffuse.jl` | The Julia test, part e. |

Part a compares the end of the run, the message, the warnings and the printed lines. Part b compares
the code, the penalty and the value of the objective at the initial values, for three data sets and five
settings (`riccati_tol = -1`; MATLAB's defaults; no switch to the univariate filter; `kalman_algo = 2`;
`presample = 4`), and the end of the `estimation` command. Part c does the same on NKM with the piecewise
Kalman filter (10 observations: on more, MATLAB's regime searches with a negative variance take minutes
per evaluation) and the inversion filter (120), without and with missing observations.

Part d: `kalman_algo` 0, 2 and 4 with the inversion filter (NKM, 20 observations). `IVF_posterior.m` never reads the
option. `kalman_algo = 4` sets `lik_init = 3` (`dynare_estimation_init.m:152-156`), hence `qz_criterium = 1 + 1e-6` instead of
`1 - 1e-6` (`select_qz_criterium_value.m`): this changes the penalty where the Blanchard-Kahn conditions fail (point
`bk`, `phipi = 0.5`: 1.09007808 against 1.09007391), and nothing else. The smoother after the estimation is the inversion
filter's, which ignores the option, or the piecewise Kalman smoother, which is univariate whatever `kalman_algo`; with
`lik_init = 3` its initial variance comes from the diffuse filter's formulas, which for a stationary model is the
unconditional variance. All the smoothed variables and shocks are compared.

Part e does as part b with the diffuse filter (`diffuse_filter`), four data sets and six settings (`kalman_algo` 3, or 4 for
`univariate`; `presample` 0, 1 and 4).

## Known differences (tested with `@test_broken`)

- `nkm_ivf_missing2` (printed lines): with missing observations in several series, MATLAB's `fprintf` takes
  all the names of the series and then all those of the shocks, and prints wrong pairs ("The data series yg
  contains NaN, I am therefore dropping shock pi"). Dynare.jl prints each series with its shock. With
  one such series (`nkm_ivf_missing`) the lines are the same.

Not compared: the advice on `use_calibration` that `dynare_estimation_1.m` prints after an error in these
checks (Dynare.jl doesn't print it).

## Tolerance

`|Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)`; codes and messages exactly (MATLAB's message must be contained
in Dynare.jl's). One point is listed as ill conditioned and compared with the criterion of
`../measured_noise.jl`: `nkm_negvar2`, full data, piecewise Kalman filter (value -2.4e5, almost all of it
from period 9, where `F` is nearly singular). MATLAB's own value moves by 2.6e-3 there when the parameters are nudged by 1e-13 (row
`move`, measured by `make_fixtures.m`).

## How it was run

MATLAB R2026a, Dynare 7.2 (arm64), stock files (`../_common/use_stock_dynare72.m`), Apple M4 Mac mini,
2026-12-23: `./run_matlab.sh` (about 2.5 minutes); parts a and c were rerun alone after their case lists
changed. Part e (run as `PART=d` before the kalman_algo part took that letter; `make_fixtures.m` and the lead's rerun as `PART=e` agree): 2026-12-24, same versions, about 50 s; its data come from `../covariance_checks/run_matlab_smoother.sh`. MATLAB R2026a can crash at exit after the script has finished (exit status 137): judge by the last
line of each fixture.
Part d (`kalman_algo`) was added and run alone on 2026-12-24 (20 seconds; same machine and versions).
