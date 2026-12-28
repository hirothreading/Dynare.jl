# The options `analytic_derivation` and `analytic_derivation_mode`

`estimation(..., analytic_derivation)` and `osr(..., analytic_derivation)` against MATLAB Dynare 7.2 (stock files): the gradient of the log likelihood and of
the log posterior with respect to the estimated parameters, the Hessians made from it, the full Hessian after the mode search, the mode searches of csminwel and
newrat with it, and the gradient of the objective of `osr`.

Ported: the `analytic_derivation` parts of `estimation/dsge_likelihood.m`, `dynare_estimation_init.m`, `dynare_estimation_1.m`, `priordens.m`,
`kalman/likelihood/kalman_filter.m`, `kalman_filter_ss.m`, `computeDLIK.m`, `univariate_kalman_filter.m`, `univariate_kalman_filter_ss.m`,
`univariate_computeDLIK.m`, `univariate_computeDstate.m`, `optimization/csminwel1.m`, `newrat.m`, `dynare_minimize_objective.m`, `+osr/run.m`, `+osr/objective.m`, and the
second derivatives (`d2flag`) of `+identification/get_perturbation_params_derivs.m` and `hessian_sparse.m`.

| File | What it is |
|---|---|
| `cases.txt` | the fixed points: model, macro variables, data, options, modes of `analytic_derivation_mode`, Hessians, number of points |
| `fs2000.mod`, `fs2000_common.inc` | the three `fs2000_analytic_derivation*.mod` files of Dynare's test suite in one (`SOURCE.md`) |
| `sw2007.mod`, `nkm.mod` | Smets and Wouters (2007) with its 36 parameters; the NKM without its OccBin constraint, also with measurement errors |
| `make_data.m` | `fs2000_data.csv`, `fs2000_newrat_data.csv`, `fs2000_missing_data.csv` |
| `make_fixtures.m` | `fixtures.csv`: `dsge_likelihood` at the fixed points (about two minutes) |
| `searches.txt`, `make_searches.m` | `searches.csv`, `trace_*.csv`, `derivs_*.csv`: the `estimation` commands with csminwel and newrat (about ten minutes, nearly all of it Smets and Wouters) |
| `osr_cases.txt`, `osr_level.mod`, `make_osr.m` | `osr.csv`: the `osr` commands, and the objective and its gradient at fixed points |
| `check_faults.m` | `checks.txt`: where MATLAB's derivatives are wrong or stop |
| `run_matlab.sh` | runs one of these scripts |
| `test_analytic_derivation.jl` | the test |

## What is compared, and the tolerances

- **Fixed points** (the initial values and one or two others; with and without measurement errors, correlated or not, multivariate and univariate
  filter, missing observations, `lik_init = 2`, `presample`, the full filter `riccati_tol = -1`, modes 0, 1 and -2): the value of the
  objective, with the option and without it, 1e-9; the gradient 1e-7, `|Julia - MATLAB|/max(1, |MATLAB|)`; the outer-product (`opg`), asymptotic and full Hessians 1e-6
  relative to the scale of each entry, `sqrt(|H_ii H_jj|)` (the rule of `../hessian`).
- **Mode searches**: the replay of MATLAB's (Dynare.jl's optimizer gets MATLAB's values, gradients and Hessians and must ask for MATLAB's points in order
  and end where MATLAB ends, 1e-9); then the command itself: the mode within 0.01 posterior standard deviations, the standard deviations within 1e-2, the
  Laplace approximation within 1e-2 (the tolerances of `../hessian` for the command). Not the last for newrat stopped after two iterations (NKM, Smets and Wouters): its
  univariate steps (`mr_gstep.m`) are finite differences of the likelihood also with this option, and their rounding errors decide where it is then.
- **osr**: the loss 1e-9, its gradient 1e-7, the loss at the end of Dynare.jl's own search 1e-7.
- **Two ways to the gradient**: where only the gradient is needed (csminwel) and the filter is the multivariate one, it comes from a pass back through the filter
  (`multivariate_likelihood_adjoint`), which Dynare doesn't have; with a Hessian, or the univariate filter, from MATLAB's recursions. Both are compared with MATLAB at every point.
- **Against finite differences** of Dynare.jl's own likelihood (two-sided, one Richardson extrapolation from the steps `h` and `h/2`,
  `h = 1e-4 max(|x|, 0.01)`, full filter): the gradient within 1e-5, the Hessian within 1e-5 of the finite differences of the gradient. The
  bounds: the rounding error of a value `f` of size 1e3 is about 1e-12, divided by `h` (1e-6 for the smallest parameters) 1e-6; the values
  measured on the M4 are 2e-9 to 2e-7, so the bound is 50 times the largest. In mode -2 the second derivatives of the model are themselves finite differences with
  steps of 2.5e-3 (`hessian_sparse.m`; 5e-5 measured), bound 1e-3.
- The command runs with the argument `params_derivs_order=0` of the preprocessor: see "The preprocessor" below.

## Where Dynare.jl departs from MATLAB (`checks.txt`)

- **Calibrated covariances beside estimated standard deviations.** The likelihood keeps a calibrated covariance of the measurement errors (and, when a correlation
  of the shocks is estimated, of the shocks) constant while a standard deviation changes (`check_for_calibrated_covariances.m`); MATLAB's derivatives hold the *correlation*
  constant, and are wrong (1 % of the gradient in the example). Dynare.jl's derivatives are those of the likelihood.
- **`presample`.** When the filter reaches its steady state before the end of the presample, `kalman_filter_ss.m` and `univariate_kalman_filter_ss.m` add the rest
  of the presample to the gradient and the Hessian, although not to the likelihood. Not here.
- **`lik_init = 5`**: MATLAB takes the derivatives of the initial variance as zero: a wrong gradient. By its code `lik_init = 4` has the same fault where the Riccati equation is solved (not seen: on
  this Mac MATLAB has no solver for it and switches to `lik_init = 1`, before the derivatives). Dynare.jl: an error for both.
- **Parameters without a value** (Smets and Wouters has three): MATLAB takes `NaN - NaN` for a parameter that the steady state changes and switches to
  mode -2, finite differences. Here the mode stays 0.
- **`osr`**: with the option MATLAB minimizes the weighted second moments about zero, `Var(y) + E(y)E(y)'`, not the variances: another optimum when a
  target variable has a steady state other than zero (`osr_level`). Here the option changes the gradient only. The test checks that MATLAB's loss and gradient are
  Dynare.jl's plus these terms. A model declared with `model;` stops in MATLAB at order 1 (no `dynamic_g2.m`), unless another command needs the second derivatives.
- **Where the derivatives are computed**: MATLAB's optimizers compute them at every point of a line search, Dynare.jl only where they are used. In mode -2 the finite
  differences stop MATLAB when one of their points has no solution (newrat on the NKM without the limit on its iterations, in iteration 6); that can still happen here at the points where a gradient is needed.

Reproduced: csminwel after a "cliff" takes the gradients of the wrong point (`csminwel1.m`, lines 167, 200 and 254); the sign of MATLAB's asymptotic Hessian (minus the
expectation of the second derivatives of minus the log likelihood, without the prior).

## The preprocessor

With `analytic_derivation` in the file, both preprocessors write the derivatives of the model with respect to the parameters (`DynamicParamsDerivs.jl`,
`StaticParamsDerivs.jl`), which Dynare.jl doesn't use here: Julia compiles them for minutes for a medium-scale model, and the preprocessor stops on a model with
`STEADY_STATE()` (the NKM). The argument `params_derivs_order=0` avoids both. `analytic_derivation_mode` is an option of `osr` only in the grammar of Dynare 7.2.
