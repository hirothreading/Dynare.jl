# `estimation(analytic_derivation)` stops with missing observations and with `analytic_derivation_mode=-1`, with unrelated errors

## Summary
1. With missing observations and the multivariate Kalman filter the estimation stops with `Brace indexing is not supported for variables of type double`. With the univariate filter (`kalman_algo=2`) it runs, although the manual says that the option works only without missing observations.
2. With `analytic_derivation_mode=-1` (finite differences) and an estimated measurement error it stops with a message about `reshape`.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare missing` (multivariate filter), `dynare missing -DCASE=2` (univariate filter) and `dynare missing -DCASE=3` (mode -1):

```
// estimation(analytic_derivation) with missing observations: CASE=1 multivariate filter, CASE=2 univariate filter.
//   CASE=3: analytic_derivation_mode=-1 (set in options_) with an estimated measurement error.
@#ifndef CASE
@#define CASE = 1
@#endif
var y c;
varobs y c;
varexo e u;
parameters rho a;
rho = 0.8; a = 0.5;
model(linear);
y = rho*y(-1) + e;
c = a*y + 0.3*c(-1) + u;
end;
shocks;
var e; stderr 1;
var u; stderr 0.8;
var y; stderr 0.3;
var c; stderr 0.3;
end;
stoch_simul(order=1, periods=200, irf=0, nomoments, noprint);
verbatim;
Y = oo_.endo_simul';
end;
@#if CASE < 3
verbatim;
Y(20:25, 1) = NaN;
end;
@#endif
verbatim;
writetable(array2table(Y, 'VariableNames', {'y', 'c'}), 'data1.csv');
end;
estimated_params;
rho, 0.8, beta_pdf, 0.8, 0.1;
stderr e, 1, inv_gamma_pdf, 1, 2;
stderr y, 0.3, inv_gamma_pdf, 0.3, 2;
end;
@#if CASE == 1
estimation(datafile='data1.csv', order=1, kalman_algo=1, mode_compute=4, silent_optimizer, mh_replic=0, plot_priors=0, nograph, analytic_derivation);
@#endif
@#if CASE == 2
estimation(datafile='data1.csv', order=1, kalman_algo=2, mode_compute=4, silent_optimizer, mh_replic=0, plot_priors=0, nograph, analytic_derivation);
@#endif
@#if CASE == 3
options_.analytic_derivation_mode = -1;
estimation(datafile='data1.csv', order=1, mode_compute=4, silent_optimizer, mh_replic=0, plot_priors=0, nograph, analytic_derivation);
@#endif
verbatim;
fprintf('CHECK CASE @{CASE}: the estimation ended, rho = %.4f\n', oo_.posterior_mode.parameters.rho);
end;
```

Output (the prefix `CHECK` of each line is left out):

```
== missing -DCASE=1
ERROR: Brace indexing is not supported for variables of type double.
  in dsge_likelihood line 560
  in penalty_objective_function line 33
  in csminwel1 line 100
== missing -DCASE=2
CASE 2: the estimation ended, rho = 0.8339
== missing -DCASE=3
ERROR: Number of elements must not change. Use [] as one of the size inputs to automatically calculate the appropriate size for that dimension.
  in get_perturbation_params_derivs line 302
  in compute_analytic_derivation_info line 894
  in dsge_likelihood line 471
```

## Analysis
1. `matlab/estimation/dsge_likelihood.m`: with missing observations it calls `missing_observations_kalman_filter`, which computes no derivatives, and then takes the output apart as if it had (lines 559-562, `LIK1=LIK; LIK=LIK1{1};`).

2. `matlab/+identification/get_perturbation_params_derivs.m`, lines 295-302. In mode -1 `xparam1 = get_all_parameters(estim_params_, M_)` contains the standard errors of the measurement errors too, while `totparam_nbr` counts the shocks, their correlations and the parameters of the model. The Jacobian has too many columns for the `reshape` on line 302.

## Suggested fix
For the first, a clear error (or the univariate filter, as for a singular forecast error variance) before the filter is called. For the second, leave the measurement errors out of `xparam1`. No patch.
