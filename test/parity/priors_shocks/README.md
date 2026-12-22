# Weibull priors and shock/measurement-error covariances: MATLAB Dynare 7.2 parity

Four estimation-input cases from pydynare's list of Dynare bugs (`PYDYNARE_TRIAGE.md`, items 1, 2, 5
and 14; pydynare #34, #985, #418, #983), checked on Smets and Wouters (2007): the general functionality
test of the port. All checks are deterministic: no mode search, no MCMC.

## Files

| File | What it is |
|---|---|
| `ps_model.inc` | Lines 1-341 of `../sw2007/sw2007_common.inc` (header, declarations, calibration, model, `steady_state_model`): no `shocks`, `estimated_params` or `varobs`. |
| `ps_weibull.mod` | Weibull priors: `csadjcost` (4, 1.5) and `stderr em` (0.3, 0.2) without a shift; `csigl` (2, 0.75, p3 = 0.25) and `crpi` (1.5, 0.25, p3 = 1) shifted; `cfc` (1.25, 0.125, p3 = 1, p4 = 2). |
| `ps_corr_calib.mod` | Case (a): `corr eb, eqs = 0.3; corr ea, ew = -0.2;` calibrated, all standard deviations estimated, no correlation estimated. |
| `ps_cov_calib.mod` | Case (b): `var eb, eqs = 0.2;` (a covariance) calibrated, all standard deviations estimated, no correlation estimated. |
| `ps_corr_first.mod` | Case (c): `corr em, epinf` estimated and listed **before** the standard deviations, plus a calibrated `corr eb, eqs = 0.05` and a calibrated covariance `var ea, ew = 0.01`. |
| `ps_me.mod` | Case (d), measurement errors on the 7 observables: calibrated `corr dy, dc = 0.4`, calibrated covariance `var dinve, dw = 0.01`, calibrated `corr dy, labobs = 0.5` whose variance of `labobs` is calibrated at 0, `corr pinfobs, robs` estimated and listed first; the 7 standard deviations estimated (`labobs` with a uniform prior on [0, 1]). |
| `ps_me_unobs2.mod`, `ps_me_unobs1.mod`, `ps_me_unobs12.mod` | #418: `corr dy, y`, `corr y, dy`, `corr y, c` in `estimated_params` (`y` and `c` are not observed). |
| `ps_me_stderr_unobs.mod` | `stderr y` in `estimated_params` (`y` is not observed). |
| `ps_nkm.mod` | Case (a) with OccBin: NKM (`../occbin_nkm/NKM_common.inc`, data `../occbin_nkm/nkm_data.csv`, 120 observations) with `corr epsi, epss = 0.3` calibrated, `stderr epsi` and `stderr epss` estimated, and `occbin_setup(likelihood_piecewise_kalman_filter)`. |
| `ps_uniform.mod` | #983: a uniform prior on `crhoms` and `calib_smoother(datafile='usmodel_data.csv', first_obs=1, parameter_set=prior_mode) y;`. |
| `make_fixtures.m` | Writes `fixtures.csv` (see below). |
| `record_behaviour.m` | Writes `behaviour.txt`: what MATLAB does with the `ps_me_*unobs*` files and `ps_uniform.mod`. |
| `run_matlab.sh` | Runs one of the two scripts on copies in a temporary folder (batch mode, output redirected). The data are `../sw2007/usmodel_data.csv` and `../occbin_nkm/nkm_data.csv`. |
| `fixtures.csv`, `behaviour.txt` | Results. |
| `test_priors_shocks.jl` | The Julia test. |

None of the `.mod` files has an estimation command. MATLAB: `make_fixtures.m` runs each file, then
`dynare_estimation_init` (datafile `usmodel_data.csv`, `first_obs=1`): `set_prior`,
`check_for_calibrated_covariances` and the bounds of the estimation, as the `estimation` command does.
Julia: the test runs each file and evaluates at the same points.

## MATLAB sources

`distributions/weibull_specification.m`, `estimation/set_prior.m`, `estimation/priordens.m`,
`distributions/lpdfgweibull.m`, `distributions/compute_prior_mode.m`, `estimation/prior_bounds.m`,
`set_all_parameters.m`, `estimation/check_for_calibrated_covariances.m`,
`estimation/dynare_estimation_init.m`, `estimation/dsge_likelihood.m`,
`estimation/check_bounds_and_definiteness_estimation.m`, `kalman/evaluate_smoother.m`.

## Fixtures (`fixtures.csv`: `variant,point,quantity,name,name2,value`)

- Per variant and estimated parameter (`point` empty): `pshape`, `p1` ... `p7` of `bayestopt_`, the
  prior bounds (`prior_lb`, `prior_ub`: `prior_bounds` with `prior_trunc = 0`) and the bounds of the
  estimation (`lb`, `ub`: those intersected with the bounds of `estimated_params`); `nvx`, `nvn`, `ncx`,
  `ncn`, and whether `estim_params_.calibrated_covariances(_ME)` exist.
- At four points: `prior_mean` (`bayestopt_.p1`), `initial` (the initial values of `estimated_params`),
  `calibration` (`get_all_parameters`: the values of the `.mod` file) and `perturbed` (the average of
  `initial` and `calibration`; for `ps_nkm`, whose initial values and calibration are its prior means,
  `p1 + 0.5*p2.*sin(1:np)`): `param`, the log prior density of each parameter (`lpdf`) and in total
  (`logprior`), `M_.Sigma_e` and `M_.H` after `set_all_parameters` (all entries; `H` only when it is a
  matrix), the `info` code of `dsge_likelihood` and, where it is 0, `loglik` and `logpost` with
  `riccati_tol = -1` (the full Kalman filter in every period; Dynare.jl's default is MATLAB's 1e-6
  since 2026-12-22, and the test sets -1 explicitly; for `ps_nkm` the OccBin piecewise Kalman filter).
- `weibull_specification(mu, sigma^2, lb)` at 19 cases (`point` = `mu;sigma;lb`): `shape` and `scale`, or
  the `error` message.

## Tolerance

`|Julia - MATLAB| <= tol * max(1, |MATLAB|)` with tol = 1e-12 for the Weibull shape and scale, and 1e-9
for everything else (as `../sw2007`). Nothing was loosened.

## How it was run

MATLAB R2026a (26.1.0.3276743, Update 3), Dynare 7.2 (arm64), Apple M4 Mac mini, 2026-12-21, one MATLAB
session at a time:

```
./run_matlab.sh make_fixtures      # about 8 s of script time plus MATLAB's start-up
./run_matlab.sh record_behaviour   # about 10 s
```

MATLAB R2026a crashes at exit after `make_fixtures` ("fatal error", exit status 137), once the script has
finished and closed `fixtures.csv` (its last line is the last `weibull_specification` case): the same
known exit crash as in `../forecast` and `../stoch_simul`.

Julia: `julia --project=.. --check-bounds=yes -e 'using Dynare, Test; include("parity/priors_shocks/test_priors_shocks.jl")'`
from `test/` (about 12 s after compilation). Result on 2026-12-21 (Julia 1.12.5, Mac mini):
`Weibull priors and shock/measurement-error covariances (MATLAB Dynare 7.2) | Pass 271, Broken 1, Total 272`
(the broken test is the Weibull shape 255.8 below).

## What MATLAB 7.2 does, and Dynare.jl

**Weibull priors (#34).** MATLAB solves `gammaln(1+2/k) - 2*gammaln(1+1/k) = log(1+sigma2/(mu-lb)^2)`
(`fminbnd` on [1e-9, 100], then `fzero` from that point) and sets `scale = (mu-lb)/gamma(1+1/k)`; `p3` is
a lower bound that shifts the distribution (`lpdfgweibull(x, k, scale, p3)`, prior mode
`p3 + scale*((k-1)/k)^(1/k)`, prior bounds `[p3, Inf]`); `p4` is stored and never used. Dynare.jl now does
the same (`weibull_specification` in `src/distributions/distribution_parameters.jl`; a shifted prior is
`Weibull(k, scale) + p3`). The root is bracketed in [1e-9, 100] (the upper end doubled while the
residual is positive) and found by bisection. Results of `weibull_specification` (gap to MATLAB):

- shapes 0.31 to 127.5 (coefficients of variation from 5 down to 0.01, with and without a lower
  bound): at most 3.7e-13;
- shape 255.8 (coefficient of variation 0.005): 3.5e-12, above the 1e-12 tolerance, `@test_broken`.
  The root is only fixed to about 2e-12 relative there: the arguments `1+2/k`, `1+1/k` are rounded to
  Float64, so the residual is a staircase with steps of about 1e-16 and a slope of about 2e-7. Against
  the root computed in 256-bit arithmetic (255.78217107156308, same right-hand side) Dynare.jl's root is
  9.3e-13 off and MATLAB's 2.5e-12;
- coefficient of variation 1e-4: MATLAB's `fzero` leaves k > 0 and returns shape -12826.2 (no Weibull
  distribution; pydynare #34 reported it with Octave); MATLAB's `priordens` then returns a complex log
  density (8.3205 + 3.1416i at 1; run once by hand, not in the scripts). Dynare.jl returns the positive
  root 12824.8;
- coefficient of variation 1e-8: `log(1+1e-16)` is 0 in floating point, so there is no root; MATLAB
  returns shape -1.9e8, Dynare.jl NaN, and a prior with it raises an error;
- an expectation below the lower bound: the same error message as MATLAB.

Before: every Weibull prior failed when `estimated_params` was read (the equation had a sign error and
no root in the bracket: Roots' "not a bracketing interval"), and `prior!` passed a standard deviation
where a variance was expected. `ps_weibull.mod` now agrees with MATLAB for the hyperparameters (1e-12),
the prior means, modes, bounds, log densities, log likelihood and log posterior (gaps below 3e-13).

**Shock covariances (#985).** `set_all_parameters.m` rebuilds `Sigma_e = D*Correlation_matrix*D` when a
shock standard deviation or correlation is estimated; `M_.Correlation_matrix` holds only the `corr`
statements of the `shocks` blocks (the preprocessor does not write covariances into it). Then the
calibrated covariances recorded by `check_for_calibrated_covariances.m` (non-zero off-diagonal entries
of `M_.Sigma_e` when estimation starts, minus the estimated correlations) are put back, but for shocks
only when at least one shock correlation is estimated; for measurement errors (`H`,
`Correlation_matrix_ME`) always. So:

- (a) `corr eb, eqs = 0.3` with the standard deviations estimated, no estimated correlation: the
  correlation is kept and the covariance follows the standard deviations;
- (b) `var eb, eqs = 0.2` (a covariance) with the standard deviations estimated, no estimated
  correlation: the covariance is set to 0, so the log posterior equals that of the model without the
  covariance (-96899.425318297319 at the prior mean, as `../sw2007`'s default set-up). This is arguably
  a MATLAB bug; Dynare.jl replicates it;
- (c) with an estimated correlation (`ps_corr_first.mod`): the calibrated `corr eb, eqs` and `var ea, ew`
  are both frozen at their calibrated covariance; the estimated correlation multiplies the current
  standard deviations, wherever it is listed;
- (d) measurement errors (`ps_me.mod`): calibrated off-diagonal entries are frozen (`corr dy, dc`,
  `var dinve, dw`) except one whose calibrated value is 0 (`corr dy, labobs` with the variance of
  `labobs` calibrated at 0), which follows the correlation; the estimated `corr pinfobs, robs` uses the
  current standard deviations.

Before, Dynare.jl kept the `shocks` block's covariance matrices and only changed the estimated entries:
`Sigma_e` differed from MATLAB's by up to 0.2 (cases a and b, and frozen entries), `H` by up to 0.05, the
estimated correlation used the variances of the previous evaluation when it was listed before its
standard deviations (the "no memory" test failed), and at several points the likelihood failed (`log` of
a negative number: the frozen covariance made `Sigma_e` indefinite). Now `set_estimated_parameters!`
rebuilds both matrices as MATLAB after setting all the parameters (`rebuild_covariances!`,
`src/estimation/likelihood.jl`); the shocks blocks record `Work.Correlation_matrix`,
`Work.Correlation_matrix_ME` and the calibrated matrices. All the callers (likelihood, mode search,
MCMC, smoothers, OccBin PKF and IVF, prior predictive draws) set the parameters through this function.
`Sigma_e` and `H` agree with MATLAB to the last bit at all points of the five SW2007 variants and of
`ps_nkm.mod` (OccBin piecewise Kalman filter); log likelihoods and log posteriors within 3e-13.

The points where MATLAB's `dsge_likelihood` rejects the parameters have no likelihood fixture:
`calibration` in the SW2007 variants (info 41: `crhoms`, `crhopinf`, `crhow`, `cmap`, `cmaw` are 0 in the
file's calibration, below their lower bounds) and `prior_mean` in `ps_corr_first.mod` (info 43: with the
frozen covariance of `eb, eqs` and the prior means of the standard deviations, `Sigma_e` is not positive
definite). Dynare.jl has no check of the definiteness of `Sigma_e` and `H` (MATLAB's
`check_bounds_and_definiteness_estimation.m`, info 43, 44, 71, 72): not covered here. At the info-43
point (`Sigma_e` has the eigenvalue -0.0457) Dynare.jl's `loglikelihood` throws a `DomainError` (`log`
of a negative number) and `DSGELogPosteriorDensity` returns -Inf: the point is rejected there by
accident, not by a check, and another indefinite `Sigma_e` could give a finite value.

Not replicated, recorded: MATLAB reads the calibrated covariances when each estimation-type command
starts (from the `M_` the previous command left); Dynare.jl records them at the end of each `shocks`
block. They differ only in a file with two estimation-type commands where an off-diagonal entry is 0
in the calibration and non-zero after the first command. `shocks(overwrite)` resets `M_.Sigma_e`,
`M_.Correlation_matrix`, `M_.H` and `M_.Correlation_matrix_ME` in MATLAB; Dynare.jl resets none of them
(as before this change).

**Measurement errors on unobserved variables (#418).** MATLAB (`behaviour.txt`): `corr dy, y` and
`corr y, dy` (with `y` not observed) run without a message: `set_prior.m:159` assigns the one index found
to both columns of `corrn_observable_correspondence` (`[1 1]`), so `Correlation_matrix_ME(1,1) = 0.5` and
the variance of the measurement error on `dy` is halved (0.04 becomes 0.02). `corr y, c` (both
unobserved) stops in `set_prior.m:159` with a size mismatch; `stderr y` stops in `set_prior.m:97` with
"The variable y has to be declared as observable since you assume a measurement error on it.". Dynare.jl
stopped on a `MethodError` (`convert` of `Pair{Int64, Nothing}`); it now raises MATLAB's message for
all four.

**Prior mode of a uniform prior (#983).** MATLAB's `set_prior.m` sets the prior mode (`p5`) of a uniform
prior to NaN, and `calib_smoother(parameter_set=prior_mode)` (`ps_uniform.mod`) stops with "The steady
state has NaNs or Inf." (`DsgeSmoother.m:151`, `behaviour.txt`). Dynare.jl uses
`Distributions.mode(Uniform)`, the mean (0.50495 for `crhoms`), and runs the smoother. Not changed (an
error in MATLAB); the test checks that MATLAB's `p5` is NaN and skips the mode comparison for uniform
priors.
