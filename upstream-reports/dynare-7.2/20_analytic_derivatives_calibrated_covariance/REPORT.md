# Analytic derivatives of the likelihood and analytic standard errors of GMM are wrong with a calibrated covariance

## Summary
When `estimated_params` has a correlation (of shocks, or for measurement errors any standard deviation) and another covariance is calibrated, Dynare keeps the calibrated *covariance* constant. The analytic derivatives with respect to a standard error keep the *correlation* constant. So `estimation(analytic_derivation)` works with a wrong gradient, and `method_of_moments(analytic_standard_errors)` reports wrong standard errors. No message.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare likelihood` (shocks) and `dynare likelihood -DCASE=2` (measurement errors) compare the gradient of `dsge_likelihood` with finite differences of `dsge_likelihood`. `dynare gmm` compares the two ways to compute the standard errors.

```
// The analytic gradient of the likelihood with a calibrated covariance beside estimated parameters. The likelihood keeps the
// calibrated COVARIANCE of e and v constant when the standard error of e moves (check_for_calibrated_covariances.m).
//   CASE=1: shocks, corr e,v calibrated and corr e,u estimated;  CASE=2: measurement errors, their correlation calibrated.
@#ifndef CASE
@#define CASE = 1
@#endif
var y c;
varobs y c;
varexo e u v;
parameters rho a;
rho = 0.7; a = 0.5;
model(linear);
y = rho*y(-1) + e;
c = a*y + 0.3*c(-1) + u + v;
end;
shocks;
var e; stderr 1;
var u; stderr 0.8;
var v; stderr 0.7;
@#if CASE == 1
corr e, v = 0.5;
corr e, u = 0.2;
@#else
var y; stderr 0.5;
var c; stderr 0.4;
corr y, c = 0.5;
@#endif
end;
stoch_simul(order=1, periods=200, irf=0, nomoments, noprint);
verbatim;
writetable(array2table(oo_.endo_simul', 'VariableNames', {'y', 'c'}), 'data1.csv');
end;
estimated_params;
rho, 0.7, beta_pdf, 0.7, 0.1;
stderr e, 1.1, inv_gamma_pdf, 1, 2;
@#if CASE == 1
corr e, u, 0.2, beta_pdf, 0, 0.3, -1, 1;
@#else
stderr y, 0.6, inv_gamma_pdf, 0.5, 2;
@#endif
end;
estimation(datafile='data1.csv', order=1, mode_compute=0, mh_replic=0, cova_compute=0, plot_priors=0, nograph, analytic_derivation);
verbatim;
gradient_check('CASE @{CASE}', M_, options_, estim_params_, bayestopt_, oo_);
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

```
// Standard errors of GMM, analytic and by finite differences, with a calibrated covariance (e, u) beside an estimated correlation (e, v).
var y c;
varobs y c;
varexo e u v;
parameters rho a;
rho = 0.8; a = 0.5;
model(linear);
y = rho*y(-1) + e;
c = a*y + 0.3*c(-1) + u + v;
end;
shocks;
var e; stderr 1;
var u; stderr 2;
var v; stderr 0.7;
corr e, u = 0.3;
end;
verbatim;
t = (1:60)';
writetable(table(sin(t) + 0.3*cos(2.1*t), cos(1.7*t) + 0.5*sin(t), 'VariableNames', {'y', 'c'}), 'data2.csv');
end;
estimated_params;
rho, 0.8, 0, 0.99;
stderr u, 1.5, 0, 10;
corr e, v, 0.1, -1, 1;
end;
matched_moments;
y*y; c*c; y*c(-1); y*c;
end;
method_of_moments(mom_method=GMM, datafile='data2.csv', mode_compute=0, nograph, analytic_standard_errors);
verbatim;
analytic = oo_.mom.gmm_std_at_mode;
end;
method_of_moments(mom_method=GMM, datafile='data2.csv', mode_compute=0, nograph);
verbatim;
numerical = oo_.mom.gmm_std_at_mode;
fprintf('CHECK standard error of rho:       analytic %.6f, finite differences %.6f\n', analytic.parameters.rho, numerical.parameters.rho);
fprintf('CHECK standard error of stderr u:  analytic %.6f, finite differences %.6f\n', analytic.shocks_std.u, numerical.shocks_std.u);
fprintf('CHECK standard error of corr e, v: analytic %.6f, finite differences %.6f\n', analytic.shocks_corr.e_v, numerical.shocks_corr.e_v);
end;
```

Output (the prefix `CHECK` of each line is left out):

```
== likelihood
CASE 1: value 554.74218792 with the option, 554.74218792 without
  derivative with respect to stderr e    : analytic    37.264341, finite differences    41.944858
  derivative with respect to corr e, u   : analytic   -10.078342, finite differences   -10.078342
  derivative with respect to rho         : analytic   -11.984041, finite differences   -11.984041
== likelihood -DCASE=2
CASE 2: value 590.67119060 with the option, 590.67119060 without
  derivative with respect to stderr e    : analytic    58.789498, finite differences    58.789498
  derivative with respect to stderr y    : analytic    43.601423, finite differences    45.295397
  derivative with respect to rho         : analytic   -11.337763, finite differences   -11.337763
== gmm
standard error of rho:       analytic 0.016077, finite differences 0.016077
standard error of stderr u:  analytic 0.070272, finite differences 0.070272
standard error of corr e, v: analytic 0.040718, finite differences 0.066047
```

## Analysis
`matlab/estimation/check_for_calibrated_covariances.m` records the calibrated covariances, and `matlab/set_all_parameters.m` (lines 124-126 and 135-137) puts them back after every change of a standard error. The derivatives don't know about it:

- `matlab/+identification/get_perturbation_params_derivs.m`, line 733: `dSigma_e(indpstderr(jp), kk, jp) = Correlation_matrix(indpstderr(jp),kk)*sqrt(Sigma_e(kk,kk));` for every other shock `kk`;
- `matlab/estimation/dsge_likelihood.m`, lines 1021-1022: `DH(k,:,i+offset) = H(k,:) / sigma_k;`.

For a pair whose covariance is held constant the derivative is zero.

## Proposed fix
The first derivatives only. The second derivatives with a full analytic Hessian (`D2H`, `D2Om`) need the same change.

```diff
--- a/matlab/+identification/get_perturbation_params_derivs.m
+++ b/matlab/+identification/get_perturbation_params_derivs.m
@@ -734,6 +734,9 @@
                 dSigma_e(kk, indpstderr(jp), jp) = dSigma_e(indpstderr(jp), kk, jp); %symmetry
             end
         end
+        if isfield(estim_params_,'calibrated_covariances') % set_all_parameters.m keeps these covariances constant
+            tmp = dSigma_e(:,:,jp); tmp(estim_params_.calibrated_covariances.position) = 0; dSigma_e(:,:,jp) = tmp;
+        end
     end
 end
 % Compute Jacobians wrt corr parameters (these come second)
--- a/matlab/estimation/dsge_likelihood.m
+++ b/matlab/estimation/dsge_likelihood.m
@@ -1021,6 +1021,9 @@
     DH(k,:,i+offset) = H(k,:) / sigma_k;
     DH(:,k,i+offset) = H(:,k) / sigma_k;
     DH(k,k,i+offset) = 2 * sigma_k;
+    if isfield(estim_params_,'calibrated_covariances_ME') % set_all_parameters.m keeps these covariances constant
+        tmp = DH(:,:,i+offset); tmp(estim_params_.calibrated_covariances_ME.position) = 0; DH(:,:,i+offset) = tmp;
+    end
     if full_Hess
         D2H(k,k,i+offset,i+offset) = 2;
         % Advance jcount for nvn vs earlier params: D2P is zero since
```

With the patch:

```
== likelihood
CASE 1: value 554.74218792 with the option, 554.74218792 without
  derivative with respect to stderr e    : analytic    41.944858, finite differences    41.944858
  derivative with respect to corr e, u   : analytic   -10.078342, finite differences   -10.078342
  derivative with respect to rho         : analytic   -11.984041, finite differences   -11.984041
== likelihood -DCASE=2
CASE 2: value 590.67119060 with the option, 590.67119060 without
  derivative with respect to stderr e    : analytic    58.789498, finite differences    58.789498
  derivative with respect to stderr y    : analytic    45.295397, finite differences    45.295397
  derivative with respect to rho         : analytic   -11.337763, finite differences   -11.337763
== gmm
standard error of rho:       analytic 0.016077, finite differences 0.016077
standard error of stderr u:  analytic 0.070272, finite differences 0.070272
standard error of corr e, v: analytic 0.066047, finite differences 0.066047
```
