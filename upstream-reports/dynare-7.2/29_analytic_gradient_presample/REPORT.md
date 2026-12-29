# `estimation(analytic_derivation)`: wrong gradient with `presample` once the Kalman filter has converged, and with `lik_init=5`

## Summary
With `presample`, the gradient of the log likelihood includes the periods of the presample that come after the filter has reached its steady state; the likelihood leaves them out. With `lik_init=5` the derivatives of the initial variance are taken as zero. In both cases the optimizer and the Hessian get a wrong gradient, without a message.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare presample` compares the gradient of `dsge_likelihood` with finite differences of `dsge_likelihood`:

```
// The analytic gradient of the likelihood, with a presample longer than the convergence of the Kalman filter, and with lik_init = 5.
var y c;
varobs y c;
varexo e u;
parameters rho a;
rho = 0.7; a = 0.5;
model(linear);
y = rho*y(-1) + e;
c = a*y + 0.3*c(-1) + u;
end;
shocks;
var e; stderr 1;
var u; stderr 0.8;
var y; stderr 0.5;
var c; stderr 0.4;
end;
stoch_simul(order=1, periods=200, irf=0, nomoments, noprint);
verbatim;
writetable(array2table(oo_.endo_simul', 'VariableNames', {'y', 'c'}), 'data1.csv');
end;
estimated_params;
rho, 0.75, beta_pdf, 0.7, 0.1;
stderr e, 1.1, inv_gamma_pdf, 1, 2;
end;
estimation(datafile='data1.csv', order=1, mode_compute=0, mh_replic=0, cova_compute=0, plot_priors=0, nograph, analytic_derivation);
verbatim;
gradient_check('no presample', M_, options_, estim_params_, bayestopt_, oo_);
o = options_; o.presample = 50;
gradient_check('presample = 50', M_, o, estim_params_, bayestopt_, oo_);
o.kalman_algo = 2;
gradient_check('presample = 50, univariate filter', M_, o, estim_params_, bayestopt_, oo_);
o = options_; o.presample = 50; o.riccati_tol = -1;    % the filter never switches to its steady state
gradient_check('presample = 50, without the steady-state filter', M_, o, estim_params_, bayestopt_, oo_);
o = options_; o.lik_init = 5;
gradient_check('lik_init = 5', M_, o, estim_params_, bayestopt_, oo_);
end;
```

```matlab
function gradient_check(what, M_, options_, estim_params_, bayestopt_, oo_)
% The analytic gradient of dsge_likelihood against two-sided finite differences of dsge_likelihood itself.
[dataset_, dataset_info] = makedataset(options_);
options_ = select_qz_criterium_value(options_);
bounds = prior_bounds(bayestopt_, options_.prior_trunc);
x = get_all_parameters(estim_params_, M_);
f = @(y, analytic) dsge_likelihood(y, dataset_, dataset_info, setfield(options_, 'analytic_derivation', analytic), M_, estim_params_, bayestopt_, bounds, ...
                                   oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state); %#ok<SFLD>
[value, ~, ~, g] = f(x, true);
fprintf('CHECK %s: value %.8f with the option, %.8f without\n', what, value, f(x, false));
for j = 1:numel(x)
    h = 1e-5; e = zeros(numel(x), 1); e(j) = h;
    fprintf('CHECK   derivative with respect to %-12s: analytic %12.6f, finite differences %12.6f\n', bayestopt_.name{j}, g(j), (f(x+e, false) - f(x-e, false))/(2*h));
end
end
```

Output (the prefix `CHECK` of each line is left out):

```
== presample
no presample: value 546.63005217 with the option, 546.63005217 without
  derivative with respect to stderr e    : analytic    42.376240, finite differences    42.376240
  derivative with respect to rho         : analytic     0.869465, finite differences     0.869465
presample = 50: value 399.01250597 with the option, 399.01250597 without
  derivative with respect to stderr e    : analytic    48.155565, finite differences    34.084573
  derivative with respect to rho         : analytic    -3.297384, finite differences    -4.938281
presample = 50, univariate filter: value 399.01250587 with the option, 399.01250587 without
  derivative with respect to stderr e    : analytic    48.155565, finite differences    34.084574
  derivative with respect to rho         : analytic    -3.297384, finite differences    -4.938282
presample = 50, without the steady-state filter: value 399.01250587 with the option, 399.01250587 without
  derivative with respect to stderr e    : analytic    34.084574, finite differences    34.084574
  derivative with respect to rho         : analytic    -4.938282, finite differences    -4.938282
lik_init = 5: value 546.63005217 with the option, 546.63005217 without
  derivative with respect to stderr e    : analytic    41.674275, finite differences    42.376240
  derivative with respect to rho         : analytic    -0.401733, finite differences     0.869465
```

## Analysis
1. `matlab/kalman/likelihood/kalman_filter.m`, line 196, adds the derivatives of period `t` only `if t>presample`. When the filter has converged it calls `kalman_filter_ss.m`, which knows nothing of `presample` and returns the sum over all the remaining periods; line 241 adds it (`DLIK = DLIK + tmp{2};`). The likelihood itself is right, since line 252 sums `likk` after the presample. `univariate_kalman_filter.m` has the same (line 263).

2. `matlab/estimation/dsge_likelihood.m`, lines 997 and following, computes the derivatives `DP` of the initial variance only `if options_.lik_init==1`. With another value they stay at zero.

## Proposed fix
For the gradient with `presample`: sum the contributions of the periods, which `kalman_filter_ss.m` also returns, after the presample. The Hessians (`Hess = Hess + tmp{3};`) have the same fault and are not corrected by this patch. For `lik_init=5` there is no patch: an error, as for `lik_init=3`, would do.

```diff
--- a/matlab/kalman/likelihood/kalman_filter.m
+++ b/matlab/kalman/likelihood/kalman_filter.m
@@ -238,7 +238,7 @@
         end
         likk(s+1:end) = tmp2{1};
         dlikk(s+1:end,:) = tmp2{2};
-        DLIK = DLIK + tmp{2};
+        DLIK = DLIK + reshape(sum(tmp2{2}(max(1,presample-t+2):end,:),1), size(DLIK)); % the periods after the presample
         if full_Hess || asy_Hess
             Hess = Hess + tmp{3};
         end
--- a/matlab/kalman/likelihood/univariate_kalman_filter.m
+++ b/matlab/kalman/likelihood/univariate_kalman_filter.m
@@ -260,7 +260,7 @@
         end
         lik(s+1:end,:)=tmp2{1};
         dlik(s+1:end,:)=tmp2{2};
-        DLIK = DLIK + tmp{2};
+        DLIK = DLIK + reshape(sum(tmp2{2}(max(1,presample-t+2):end,:),1), size(DLIK)); % the periods after the presample
         if full_Hess || asy_hess
             Hess = Hess + tmp{3};
         end
```

With the patch:

```
== presample
no presample: value 546.63005217 with the option, 546.63005217 without
  derivative with respect to stderr e    : analytic    42.376240, finite differences    42.376240
  derivative with respect to rho         : analytic     0.869465, finite differences     0.869465
presample = 50: value 399.01250597 with the option, 399.01250597 without
  derivative with respect to stderr e    : analytic    34.084573, finite differences    34.084573
  derivative with respect to rho         : analytic    -4.938281, finite differences    -4.938281
presample = 50, univariate filter: value 399.01250587 with the option, 399.01250587 without
  derivative with respect to stderr e    : analytic    34.084572, finite differences    34.084574
  derivative with respect to rho         : analytic    -4.938281, finite differences    -4.938282
presample = 50, without the steady-state filter: value 399.01250587 with the option, 399.01250587 without
  derivative with respect to stderr e    : analytic    34.084574, finite differences    34.084574
  derivative with respect to rho         : analytic    -4.938282, finite differences    -4.938282
lik_init = 5: value 546.63005217 with the option, 546.63005217 without
  derivative with respect to stderr e    : analytic    41.674275, finite differences    42.376240
  derivative with respect to rho         : analytic    -0.401733, finite differences     0.869465
```
