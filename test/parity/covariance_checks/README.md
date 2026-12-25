# Checks of the covariance matrices of the shocks and of the measurement errors: MATLAB Dynare 7.2 parity

Dynare.jl: `src/check_model.jl`. MATLAB sources (Dynare 7.2): `check_model.m`,
`check_consistency_covariances.m`, `ispd.m`, `estimation/check_bounds_and_definiteness_estimation.m`,
`estimation/get_matrix_entries_for_psd_check.m`, `estimation/check_for_calibrated_covariances.m`,
`estimation/dsge_likelihood.m`, `+occbin/IVF_posterior.m`, `estimation/initial_estimation_checks.m`,
`get_error_message.m`.

## What MATLAB checks, and where

- `check_model.m`, called by `stoch_simul.m` only (and by the `prior` command with `moments`, which
  Dynare.jl lacks): a warning when a variable never appears in the current period; errors for a
  negative variance of a shock, a covariance of two shocks implying a correlation above 1 in absolute
  value, the same two for the measurement errors (`H` is skipped when it is zero); a bound on the
  skewness of the shocks (Dynare.jl has no skewed shocks). Dynare.jl: `check_model(context)` at the
  top of `stoch_simul_core!`. `estimation`, `calib_smoother` and the perfect foresight commands don't
  call it (part a shows what MATLAB does there instead).
- `check_bounds_and_definiteness_estimation.m`, called by the estimation objectives after the bounds
  (codes 41, 42) and before the solution: when a correlation of the shocks is estimated, `Sigma_e`
  restricted to the rows that are not zero in the calibration or whose standard deviation is
  estimated must be positive definite (`info(1)` = 43, `info(4)` = minus the sum of its negative
  eigenvalues), then the calibrated covariances it keeps must imply correlations within 1 (71); when a
  correlation of the measurement errors is estimated **or a calibrated covariance of them exists**,
  the same for `H` (44, 72). Dynare.jl: `check_definiteness_estimation!(context)` in `loglikelihood`,
  `occbin_pkf_loglikelihood` and `occbin_ivf_loglikelihood`, right after the parameters are set; the
  mode search's objective (`newrat_objective`, also used by csminwel) returns MATLAB's code and
  penalty, the posterior density (the MCMC's) `-Inf`, and the initial checks of `estimation` stop with
  MATLAB's message.

## Files

| File | What it is |
|---|---|
| `cc_model.inc` | Small linear model: `y c k`, shocks `e u v`, `varobs y c k`, `rho` estimated in every case. |
| `cc_data_shocks.inc` | The calibration that simulates `cc_data.csv`. |
| `cc_<case>.inc` | Part a, the shocks blocks and the `estimated_params` block of each case (below). |
| `cc_current.mod` | A variable (`x`) that appears only at `t-1` and `t+1`: the warning of `check_model.m`, then the Blanchard-Kahn error (indeterminacy; without `noprint`, with which MATLAB's `stoch_simul` returns the failure silently). |
| `sw_*.mod`, `sw_shocks.inc`, `sw_stderr.inc` | Part b, Smets and Wouters (2007) (`../priors_shocks/ps_model.inc`, data `../sw2007/usmodel_data.csv`). |
| `nkm_*.mod` | Part b, NKM (`../occbin_nkm/NKM_common.inc`, data `../occbin_nkm/nkm_data.csv`, 120 observations). |
| `make_fixtures.m`, `run_matlab.sh` | The MATLAB script and its launcher (`PART=a` or `PART=b` runs one part). |
| `cc_data.csv` | 200 periods simulated by MATLAB (`stoch_simul`, periods 300, drop 100): the data of part a. |
| `fixtures_calibrated.csv` | Part a: `case,command,quantity,name,name2,value,text`. |
| `fixtures_points.csv` | Part b: `variant,point,quantity,name,value`. |
| `test_covariance_checks.jl` | The Julia test. |
| `cases_smoother.txt`, `cases_smoother_occbin.txt`, `cc_diffuse.inc` | "The smoother" below: one `.mod` file per case; the small model with two random walks. |
| `make_fixtures_smoother.m`, `run_matlab_smoother.sh` | Their MATLAB script and launcher (`PART=linear` or `occbin`, `ONLY=<cases>`). |
| `ccs_*.csv` | Data written by that script: `cc_data.csv` with observations blanked, and 60 periods simulated from `cc_diffuse.inc`. |
| `fixtures_smoother*.csv` | `*_info.csv`: `case,quantity,text`; the others ragged rows `case,object,variable,values`. |
| `test_smoother_indefinite.jl` | The Julia test of the smoother. |
| `cases_smoother_diffuse.txt`, `cc_diffuse_sum.inc` | "The diffuse smoother" below: one `.mod` file per case; `cc_diffuse.inc` with the sum of its random walks. |
| `make_fixtures_smoother_diffuse.m`, `run_matlab_smoother_diffuse.sh` | Their MATLAB script and launcher (`ONLY=<cases>`; about 17 s). |
| `ccsd_gaps.csv`, `ccsd_sum.csv` | Data written by that script from `ccs_diffuse.csv`: observations blanked; the sum of the random walks. |
| `fixtures_smoother_diffuse*.csv` | As `fixtures_smoother*.csv`; the info file also has the log posterior kernel (`logpost`) of the estimation cases. |
| `test_smoother_diffuse.jl` | The Julia test of the diffuse smoother. |

### Part a: calibrated cases

Cases: `cc_ok` (consistent, control), `cc_negvar` (`var e = -1`), `cc_cov` (`var e, u = 0.02` with
standard deviations 0.1: correlation 2), `cc_me_negvar`, `cc_me_cov` (the same for measurement errors),
`cc_ow` and `cc_ow_me` (`shocks(overwrite)` resets the variances, then sets a covariance whose variances
are 0), `cc_indef` and `cc_indef_me` (calibrated correlations 0.9, 0.9, -0.9: pairwise consistent,
not positive definite), `cc_est_corr` and `cc_est_corr_me` (the same correlations as the initial values
of estimated correlations). Each with `stoch_simul(order=1, irf=0, nograph, noprint)`,
`estimation(datafile='cc_data.csv', mode_compute=0, mh_replic=0, nograph, plot_priors=0)`,
`calib_smoother(datafile='cc_data.csv')` and `perfect_foresight_setup(periods=10); perfect_foresight_solver;`
(the command text is in the fixture): whether the run ends (`status`), MATLAB's error message
(`message`), its last warning, and for `stoch_simul` the theoretical variances `oo_.var`. And per case
the objective at the initial values of `estimated_params` (`dynare_estimation_init`, then
`dsge_likelihood` with `riccati_tol = -1`): `info(1)`, `info(4)`, the value.

What MATLAB does (fixtures): `stoch_simul` stops with `check_model.m`'s messages in the six cases with
a negative variance or an inconsistent covariance; `cc_indef` stops later ("Matrix must be positive
definite."); `estimation` stops in the initial checks with 44 (`cc_me_cov`, `cc_ow_me`, `cc_indef_me`,
`cc_est_corr_me`: a calibrated covariance of the measurement errors is enough), 43 (`cc_est_corr`), 46
"Likelihood is a complex number" where `Sigma_e` is indefinite or a variance negative but no
correlation is estimated (`cc_negvar`, `cc_cov`, `cc_me_negvar`, `cc_indef`: no check), and with
"too many shocks have been calibrated with a zero variance" (`cc_ow`); `calib_smoother` and the perfect
foresight commands make none of these checks. `cc_current`: the warning, then "Blanchard & Kahn conditions are
not satisfied: indeterminacy."

### Part b: the objective at points with estimated correlations

`dynare_estimation_init`, then `dsge_likelihood` (`riccati_tol = -1`; NKM: the OccBin piecewise Kalman
filter) or `occbin.IVF_posterior` (`nkm_corr_ivf`) at the prior mean, the initial values, and points
that set the estimated correlations: `mild` (0.5, 0.5, 0.3; NKM 0.3, 0.2, -0.1), `indefinite` (0.9,
0.9, -0.9), `outside` (0.995, 0.9, -0.9: above the upper bound 0.99, code 42 before 43). Variants:
`sw_corr` (three correlations of shocks), `sw_me` (measurement errors on 3 of the 7 observables,
their correlations estimated: the check is on those 3 rows), `sw_both` (both; 43 comes first),
`sw_zero` (`ew` with variance 0, not estimated: the check skips its row, so the points pass where a
check of the whole matrix would reject them), `sw_calcov` (a calibrated covariance `var ea, ew = 0.01`
with an estimated correlation: at the prior mean the correlation is 1 to rounding, 43 with penalty
0), `nkm_corr_pkf`, `nkm_corr_ivf`, `nkm_me_pkf`. Quantities: `info1`, `info4`, `fval` (minus the log
posterior), `logprior`. Dynare.jl: `newrat_objective` (value, code, penalty) and the posterior density.

Codes 71 and 72 are ported but have no fixture: a point that passes the definiteness check of the rows
that are not zero can't fail the consistency check of the calibrated covariances, except by rounding
(their rows are among those rows, and a positive definite matrix has correlations below 1), so
MATLAB's objectives don't return them.

No mode search or MCMC: at a rejected point MATLAB's optimizers minimize `base_penalty + info(4)`
(`optimization/penalty_objective_function.m`), as Dynare.jl's newrat and csminwel do with the code and
penalty of `newrat_objective`, and MATLAB's MCMC takes `logpost = -fval = -Inf` and rejects the draw
(`estimation/posterior_sampler_iteration.m`), as Dynare.jl's with the posterior density's `-Inf`. Part b
shows that the code, the penalty and the value agree at such points, so a mode search or an MCMC that
crosses them is treated alike.

## The smoother

What MATLAB 7.2 does where the forecast error variance `F` of a period is not positive definite
(`kalman/DsgeSmoother.m`, `kalman/missing_DiffuseKalmanSmootherH1_Z.m`, `kalman/missing_DiffuseKalmanSmootherH3_Z.m`):

- **Multivariate smoother** (the default). If a variance of `F` (its rows observed in the period) is below `kalman_tol`, so
  also a negative one, or `F` divided by its standard deviations has `rcond < kalman_tol`, it returns code 422 and
  the run stops: "Kalman filter: F is singular in stationary period. Stochastic singularity detected."
  Otherwise it uses `inv(F)`, whatever the signs of the eigenvalues, forward and backward; the results are
  real numbers. So a covariance that implies a correlation above 1 (`cov`, `ow`, `indef`) runs, a negative variance
  stops the run if it makes a variance of `F` negative.
- The error of code 422 is raised by `print_info.m` only if `options_.noprint` is false. After
  `stoch_simul(noprint)`, which sets it for good, MATLAB goes on with the univariate smoother (`*_noprint`).
- **Univariate smoother** (`kalman_algo` 2 or 4): never stops. An observation whose variance, given the observations
  before it, is not above `kalman_tol` is skipped, in the filter and in the backward pass. The results depend on the
  order of the observed variables.
- **Diffuse filter**: the first periods with `Finf` nonsingular use `F` only through sums and products: no test. If `Finf` is
  singular but not zero (code 420), or `Fstar` is singular where `Finf = 0` (421), the univariate smoother runs on the whole
  sample, whatever `noprint`; then negative variances in later periods are skipped too (`d3_*`), where with a
  nonsingular `Finf` they stop the run (`d2_*`).
- `smoother_redux`, `filter_covariance`, `filter_decomposition`, `smoothed_state_uncertainty`: the same rules.
- **OccBin smoother** (`+occbin/DSGE_smoother.m`, NKM, 10 observations): first the linear smoother, with the rules above
  (code 422 stops the run; not with `kalman_algo = 2`), then the piecewise smoother, always the univariate one: the OccBin
  update of each period is `+occbin/kalman_update_algo_3.m` (`kalman_update_algo_1.m` is reached from the likelihood only).
  Its states and shocks are real. Only its likelihood contribution, which chooses between regimes, is complex where a variance
  or `det(F)` is negative: comparisons use the real part, `min` the absolute value.

`cases_smoother.txt`: the cases of part a, each with the full data, with missing observations, and both with
`kalman_algo = 2`; `*_covdec`, `*_redux`; `singular*` (perfectly correlated shocks), `scaled` (badly scaled and indefinite),
`me_small` (`H` indefinite, `F` positive definite); `est_*` the smoother of `estimation` where the likelihood is real; `d2_*`
(diffuse filter, only the two random walks observed), `d3_*` (all four variables), `d3m_*`, `d2m_*` (the random walks first observed in
period 3), `d3x_ok` (a random walk not observed). All values: smoothed, updated and filtered variables, 3-step ahead
forecasts, shocks, measurement errors, the state in period 0, variances, decomposition.

## The diffuse smoother

`cases_smoother_diffuse.txt`, `test_smoother_diffuse.jl`: positive definite `F`, `diffuse_filter`; diffuse periods where no
nonstationary variable is observed (`Finf = 0`; `d3m_*`: periods 1 and 2; `d3e_*`: nothing observed in period 1, `Finf = 0` in 2
and 4, one random walk each in 3 and 5), a unit root that is not observed (`d3x_*`, `d3n_ok`) or that the data don't identify
(`dsum_*`: the sum of two random walks), without, with (`_me`) and with correlated (`_mecor`) measurement errors, controls
(`d2_*`), and three estimations. Each runs in MATLAB with `kalman_algo` 3 (`missing_DiffuseKalmanSmootherH1_Z.m`; the univariate
smoother after code 420: `d3x_ok`, `d3x_me`, `dsum_*`) and 4 (`<case>_ka4`, `missing_DiffuseKalmanSmootherH3_Z.m`). In exact
arithmetic the two are the same smoother.

- **Where no diffuse period has `Finf = 0`** (`d2_*`, `d3n_ok`) MATLAB's two smoothers agree to 2.3e-16 in every result.
- **`Finf = 0`, multivariate smoother** (from the code and the runs): `atilde(:,t)` is not set, so the updated variables
  are 0, and `a(:,t+1) = T*atilde(:,t)` replaces the right prediction by 0; the backward pass has `-Lstar'*r0` for
  `+Lstar'*r0` (Durbin and Koopman (2003), eq. (14)) and, for the variances, `T'*N_2*T'` for `T'*N_2*T`; if nothing is observed in
  a diffuse period `r0` and `N` stay 0. The wrong prediction enters the later innovations: without measurement errors the results are
  right again from period 4 to 7 on (all states observed), with them the gap dies out over some 35 periods, and the level of a
  random walk that is not observed stays wrong to the end (`d3x_missing`: updated and smoothed `x`, 0.05). No series of these
  cases is right in every period. The variances are right in `d3m_*`, `est_d3m` and `d3x_missing`, wrong in `d3e_*`.
- **`Finf = 0`, univariate smoother**: every series is right (smoothed variables plus measurement errors are the data), not the variances:
  at an observation with `Finf = 0` before the diffuse phase ends it leaves `N_1` unchanged, where `N_1*L_i` is right
  (`d3m_*`, `d3e_*`, `est_d3m`: gaps up to 7e-3 in the diffuse periods). In `dsum_ok`, `dsum_me` and `est_dsum` `Finf` is
  singular in the only diffuse period, MATLAB runs this smoother with `kalman_algo` 3 too (code 420), and both fixtures
  have the bug (up to 5.0e-3). `d3x_ok`, `d3x_me` and `est_d3x` take the same step, but their variances agree with the
  definition.
- **Dynare.jl** gives, from its multivariate recursion and with the plain tolerance, the univariate smoother's series and the
  variances of the multivariate one where they are right; in `d3e_*` and `dsum_*` neither of MATLAB's variances is, and Dynare.jl's are those of the
  smoother's definition: the test compares them with Gaussian conditioning in high precision on the first 8 periods
  (`csd_definition_variance`; flat prior on the diffuse states, as KalmanFilterTools' `test/test_diffuse_finf0.jl` and
  `test_diffuse_variance_selection.jl`). What the bugs
  spoil is compared too (`@test_broken`, `CSD_KNOWN`).
- **The start**: period 0 is a step of MATLAB's filter, the proper variance of period 1 is `T*Pstar*T' + R*Q*R'`. It matters where
  the data never identify a unit root, and for the updated variables of the periods with `Finf = 0` before they do;
  Dynare.jl makes the step there, and starts from `Pstar` otherwise (the same smoother). The likelihood
  (`kalman_filter_d.m`) starts from `Pstar` in both programs; `logpost` of the estimation cases agrees (`est_d3m`: with each
  `kalman_algo`; MATLAB's two values differ by 1.6e-6).
- **Measurement errors of missing observations**: NaN (`Y - Z*alphahat`), but with `kalman_algo` 2 or 4 and correlated errors MATLAB
  puts them in the state vector (`DsgeSmoother.m`): their expectation given the others, 0 if nothing is observed
  (`ok_ka2_missing`, `indef_me_ka2_missing` of `cases_smoother.txt`, `*_mecor_ka4`).
- `options_.smoothed_state_uncertainty` with `kalman_algo = 4` (or 2) and correlated measurement errors stops MATLAB ("Unable to perform
  assignment ...", `store_smoother_results.m`): `DsgeSmoother.m` doesn't take the errors out of `state_uncertainty0`. So
  `*_mecor_ka4` have no variances (the same with `estimation(smoother, smoothed_state_uncertainty, kalman_algo = 2)`). `smoother_redux` with
  `kalman_algo = 2` and correlated measurement errors stops too ("the size of the left side is 3-by-1 and the size of the right side is
  6-by-1"): no fixture, Dynare.jl runs. The variances (`Smoother.State_uncertainty`) are tested on KalmanFilterTools' smoother: Dynare.jl's
  commands don't give them with the diffuse filter.

## The diffuse smoother with the corrected lines

`test_smoother_diffuse.jl` compares every result that MATLAB's bugs spoil (`CSD_KNOWN`) also with MATLAB with the bugs corrected,
without exceptions. `../_common/use_fixed_diffuse_smoother72.m` writes a corrected copy of the installed file into the temporary run
folder; it lists each corrected line with its equation. `run_matlab_smoother_diffuse_fixed.sh` runs
`make_fixtures_smoother_diffuse_fixed.m` (`fixtures_smoother_diffuse_fixed.csv`, `fixtures_smoother_diffuse_fixed_info.csv`), stock and corrected:

- set `h3_n1` (`missing_DiffuseKalmanSmootherH3_Z.m`: `N_1` multiplied by `L_i` where `Finf = 0`): the variances of `d3m_ok`, `d3m_me`,
  `est_d3m`, `d3e_ok`, `d3e_me` with `kalman_algo` 4, and `dsum_ok`, `dsum_me`, `est_dsum` with 3 (which switches to this smoother) and
  4. The correction moves no series.
- set `h1` (`missing_DiffuseKalmanSmootherH1_Z.m`, `kalman_algo` 3): the four bugs described above. Every series and the variances of `d3m_ok`, `d3m_me`, `d3m_mecor`, `est_d3m`, `d3e_ok`, `d3e_me`,
  `d3e_mecor`, `d3x_missing`. Not corrected (from reading only; no case depends on them): a diffuse period with
  `Finf = 0` and `Fstar = 0`, where `atilde` is not set either, and one without observations, where the k-step ahead predictions
  `aK` are not set and stay 0 (in `d3e_*` the right prediction is 0 there too: it is period 1).

How it was run: MATLAB R2026a (26.1.0.3276743, Update 3), Dynare 7.2 (arm64), M4 Mac mini, 2026-12-25, about 50 s. Largest gap between
Dynare.jl and the corrected MATLAB, both sets, every result: 3.6e-16 (same machine, Julia 1.12).

## Known differences (tested with `@test_broken`)

The smoother (`CCS_KNOWN` in `test_smoother_indefinite.jl`):

- `negvar_noprint`, `d2_negw_noprint`: `noprint` of an earlier command doesn't persist in Dynare.jl: it raises MATLAB's error,
  where MATLAB goes on with the univariate smoother.
- `d3m_ok`, `d3m_cov`, `d3m_mecov`: in a diffuse period with `Finf = 0`, `missing_DiffuseKalmanSmootherH1_Z.m` doesn't set `atilde`: the
  updated variables of the period and the prediction for the next one are 0 (a bug, also with a positive definite `F`: `d3m_ok`).
  Dynare.jl doesn't reproduce it: "The diffuse smoother" below. `F` not positive definite there: Dynare.jl runs the
  univariate smoother.
- `me_cov_ka2`: the univariate smoother diverges (values up to 5e10 after 60 periods), rounding is amplified to 7e-4 of the
  values; with 15 periods (`me_cov_ka2_short`) the two agree.

The checks:


None is in the checks ported here; they are where MATLAB's run goes past the checks (`CC_KNOWN` in the
test, which also tests that both stop where they do). The complex likelihood (info 46) of `cc_negvar`,
`cc_cov`, `cc_me_negvar`, `cc_indef` and `cc_ow`, and the zero-variance check of `cc_ow`, are ported since
2026-12-23 (`../initial_estimation_checks`):

- `cc_current`: both warn, then stop on the Blanchard-Kahn conditions; MATLAB's message is "Blanchard &
  Kahn conditions are not satisfied: indeterminacy.", Dynare.jl's stoch_simul raises the solver's
  `UndeterminateSystemException`.
- `stoch_simul` of `cc_indef`: both stop on the Cholesky decomposition of the indefinite `Sigma_e`,
  with MATLAB's "Matrix must be positive definite." and Dynare.jl's `PosDefException`.

## Tolerance

`|Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)` for every number; codes and messages exactly (MATLAB's
message must be contained in Dynare.jl's). Nothing was loosened.

## How it was run

MATLAB R2026a (26.1.0.3276743, Update 3), Dynare 7.2 (arm64), stock files
(`../_common/use_stock_dynare72.m`), Apple M4 Mac mini, 2026-12-23: `PART=b ./run_matlab.sh` (about 8 s
of script time) and `PART=a ./run_matlab.sh` (about 25 s; rerun once after `noprint` was taken out of `cc_current.mod`, the other results unchanged). MATLAB R2026a crashes at exit after the script
has finished (exit status 137; the last line of each fixture is written): the known exit crash.  The two parts
were run separately. `run_matlab_smoother.sh`: 2026-12-24, same versions, about 40 s (`PART=linear`) and 3 minutes (`PART=occbin`). `run_matlab_smoother_diffuse.sh`: 2026-12-24, same
versions, about 17 s; `PART=linear` rerun the same day for `ok_missing_redux`, the other rows unchanged (`diff`).
