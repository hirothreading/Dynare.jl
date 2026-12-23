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

## Known differences (tested with `@test_broken`)

None is in the checks ported here; they are where MATLAB's run goes past the checks (`CC_KNOWN` in the
test, which also tests that both stop where they do):

- `estimation` and the objective of `cc_negvar`, `cc_cov`, `cc_me_negvar`, `cc_indef`, `cc_ow`
  (objective): no check applies (no estimated correlation), and MATLAB's Kalman filter returns a
  complex likelihood (info 46, "Likelihood is a complex number", penalty 0.1); Dynare.jl's filter
  takes the log of a negative determinant: a `DomainError`, info 50, penalty 0.1. Both reject the
  point; the code and the message differ.
- `estimation` of `cc_ow`: MATLAB's `initial_estimation_checks.m` stops first ("too many shocks have
  been calibrated with a zero variance", lines 149-151), a check Dynare.jl lacks.
- `calib_smoother`: MATLAB stops with "F is singular in stationary period" (`cc_negvar`,
  `cc_me_negvar`, `cc_me_cov`) or runs (`cc_cov`, `cc_ow`, `cc_indef`); Dynare.jl's filter stops with a
  `DomainError` (or "singular F with non-diagonal H matrix not yet supported", `cc_me_cov`).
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
were run separately.
