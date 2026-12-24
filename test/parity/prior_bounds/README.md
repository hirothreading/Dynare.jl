# The third and fourth prior parameters (`p3`, `p4`) of `estimated_params`: MATLAB Dynare 7.2 parity

Dynare.jl: `src/estimation/generalized_priors.jl`, `priors.jl`, `src/distributions/distribution_parameters.jl`. MATLAB
sources (Dynare 7.2): `estimation/{set_prior,prior_bounds,check_prior_bounds,priordens,prior_draw,draw_prior_density,
uniform_specification,lpdfgbeta,lpdfgam,lpdfig1,lpdfig2}.m`, `distributions/{beta,gamma,inverse_gamma,weibull}_specification.m`,
`distributions/{compute_prior_mode,lpdfgweibull}.m`, `utilities/estimation/check_prior_stderr_corr_skew.m`.

## What `p3` and `p4` are

| Shape | `p3` (default) | `p4` (default) |
|---|---|---|
| `BETA_PDF` | lower bound of the support (0) | upper bound (1) |
| `GAMMA_PDF`, `INV_GAMMA_PDF`, `INV_GAMMA2_PDF`, `WEIBULL_PDF` | shift, the lower bound (0) | ignored: the upper bound is `Inf` |
| `NORMAL_PDF` | lower bound of the parameter (`-Inf`) | upper bound (`Inf`); the density isn't rescaled, draws outside are drawn again |
| `UNIFORM_PDF` | lower bound | upper bound; both, without mean and standard deviation; one alone is ignored |

Bounds of a correlation given in `estimated_params` are limited to [-1, 1], also when none is given; the prior's own
bounds are not (they are what the MCMC uses).

## Files

| File | What it is |
|---|---|
| `pb_model.inc`, `pb_priors.mod` | A small model and 46 priors: every shape with default and non-default `p3`, `p4`; `estimated_params_init` and `estimated_params_bounds` on some. |
| `cases_errors.txt` | Inputs that MATLAB rejects or warns about, and controls: one `.mod` file per case. |
| `pb_sw2007.mod` | Smets and Wouters (2007) with 12 generalized priors (`../priors_shocks/ps_model.inc`, `../sw2007/usmodel_data.csv`). |
| `pb_nkm.mod` | NKM with the piecewise Kalman filter and 3 generalized priors (`../occbin_nkm`). |
| `make_fixtures.m`, `run_matlab.sh` | The MATLAB script and its launcher (`PART=priors`, `errors`, `models` or `mode` runs one part). |
| `fixtures_priors.csv`, `fixtures_models.csv` | `model,point,quantity,name,value`: hyperparameters, mode, bounds (`prior_trunc` 0, 1e-10, 0.05), starting values, densities, prior curves, draws; log prior and posterior at three points. |
| `fixtures_errors.csv` | `case,quantity,text`: how the run ends, the message, the warnings. |
| `fixtures_mode.csv` | `run,quantity,index,value`: newrat on `pb_sw2007`, its restart at the end point, the Hessian and Laplace approximation there. |
| `check_nu_bigfloat.jl` | The 256-bit solution behind the numbers on `i8` below (not a test; run it from the repository's main folder). |
| `test_prior_bounds.jl` | The Julia test. |

## Tolerance

`|Julia - MATLAB| <= 1e-9 * max(1, |MATLAB|)`. The mode follows `../newrat_sw2007`: the objective at MATLAB's end point,
newrat restarted there (exit flag, iterations, improvement at most 1e-5 per iteration), Hessian 1e-6, standard
deviations 1e-5, Laplace approximation 1e-4. Draws: two samples of 100,000 (MATLAB's `prior_draw`, Dynare.jl's `prior_draw`),
two-sample Kolmogorov-Smirnov test at 18 points, level 1e-6 per parameter (critical value 0.012). Distribution functions:
MATLAB's quantiles, and the numerical integral of the density (1e-8).

## MATLAB's behaviour that is reproduced on purpose

- **Shifted inverse gamma 2**: `inverse_gamma_specification.m` computes `s = 2*mu*(1+mu2/sigma2)` with `mu` where the shifted mean
  `mu - lb` belongs, so the prior's mean is `p3 + mu`, not `mu` (`j2`: declared 0.5, actual 0.6). Dynare.jl gives the same
  density; `mean` and `std` of the prior return the declared values, as MATLAB's `bayestopt_.p1`, `p2`.
- **Densities on the bounds** are zero for the beta, gamma and inverse gamma priors, whatever the shape parameter; the log
  density of a Weibull prior of shape 1 at its lower bound is 1 (`lpdfgweibull.m`).
- A zero starting value is an error for an inverse gamma 1 prior, also with `p3 < 0`.

## Known differences (`@test_broken`)

- `ig1_low`, `ig1_equal`, `ig2_low` (messages): `inverse_gamma_specification.m` hands `error` its arguments in the wrong order and
  prints "The prior mean5.000000e-01 (1.000000) must be above the lower bound ()of". Dynare.jl prints the message it means.
- `uniform_reversed` (message): with `p3 > p4` MATLAB stops on the starting value, with advice on `prior_trunc`; Dynare.jl says that
  `p3` must be below `p4`.
- `corr_gamma_p4` (warning): MATLAB's warning about correlations above 1 reads the `p4` that its gamma prior ignores.
- `i8`, 4 points of the density: with a standard deviation of 1% of the mean, `nu = 5002` is fixed only to about 1e-8 in Float64.
  Against a 256-bit solution MATLAB's `nu` is off by 1.45e-8 (relative) and Dynare.jl's by 1.52e-8; the two differ by 7e-10, their
  log densities by up to 3.2e-9.

Not compared: MATLAB's mode of a uniform prior is `NaN`, Dynare.jl returns its mean (`../priors_shocks/README.md`).

## How it was run

MATLAB R2026a, Dynare 7.2 (arm64), stock files (`../_common/use_stock_dynare72.m`), Apple M4 Mac mini, 2026-12-24:
`PART=<part> ./run_matlab.sh` for each part (about a minute in all). MATLAB R2026a can crash at exit after the script has finished (exit
status 137): judge by the last line of each fixture.
