# DSGE-VAR: the likelihood counts the initial observations of the VAR as observations

## Summary
`dsge_var_likelihood.m` takes the number of observations from the dataset, which also contains the `dsge_varlag` initial observations. The sums of squares have only the observations after them. So the likelihood is that of `nobs + lags` observations with the sums of `nobs`, and the DSGE prior has `lambda*(nobs + lags)` artificial observations.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare dsge_var_t` (4 lags) and `dynare dsge_var_t -DLAGS=1`. With an infinite weight on the DSGE model the likelihood is that of a VAR with known coefficients, a sum of normal log densities, which the file computes directly:

```
// The likelihood of a DSGE-VAR with an infinite weight on the DSGE prior is the likelihood of a VAR with known coefficients:
// a sum of normal log densities, one for each observation after the initial ones.
// LAGS: the number of lags of the VAR.
@#ifndef LAGS
@#define LAGS = 4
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
end;
stoch_simul(order=1, periods=200, irf=0, nomoments, noprint);
verbatim;
writetable(array2table(oo_.endo_simul', 'VariableNames', {'y', 'c'}), 'data1.csv');
end;
estimated_params;
rho, 0.8, beta_pdf, 0.8, 0.1;
end;
estimation(datafile='data1.csv', dsge_var=inf, dsge_varlag=@{LAGS}, first_obs=21, nobs=100, order=1, mode_compute=0, mh_replic=0, cova_compute=0, plot_priors=0, nograph);
verbatim;
options_.nobs = 100;      % the estimation command has added the initial observations to it
options_ = select_qz_criterium_value(options_);
[dataset_, dataset_info] = makedataset(options_, options_.dsge_varlag);
dataset_info = var_sample_moments(options_.dsge_varlag, 0, dataset_, dataset_info);
bounds = prior_bounds(bayestopt_, options_.prior_trunc);
x = get_all_parameters(estim_params_, M_);
[fval, info, exit_flag, grad, hess, SteadyState, trend_coeff, PHI, SIGMA] = dsge_var_likelihood(x, dataset_, dataset_info, options_, M_, estim_params_, bayestopt_, bounds, ...
                                                                    oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
prior = priordens(x, bayestopt_.pshape, bayestopt_.p6, bayestopt_.p7, bayestopt_.p3, bayestopt_.p4);
residuals = dataset_info.Ydata - dataset_info.Xdata*PHI;
T = size(residuals, 1);
direct = -T/2*(2*log(2*pi) + log(det(SIGMA))) - 0.5*sum(sum((residuals/SIGMA).*residuals));
fprintf('CHECK LAGS=@{LAGS}: observations in the sums %d, NumberOfObservations in dsge_var_likelihood %d\n', T, dataset_.nobs);
fprintf('CHECK   log likelihood by dsge_var_likelihood %.6f, sum of the normal log densities %.6f\n', -fval - prior, direct);
end;
```

Output (the prefix `CHECK` of each line is left out):

```
== dsge_var_t
LAGS=4: observations in the sums 100, NumberOfObservations in dsge_var_likelihood 104
  log likelihood by dsge_var_likelihood -263.929516, sum of the normal log densities -257.470582
== dsge_var_t -DLAGS=1
LAGS=1: observations in the sums 100, NumberOfObservations in dsge_var_likelihood 101
  log likelihood by dsge_var_likelihood -259.085315, sum of the normal log densities -257.470582
```

## Analysis
`matlab/estimation/dsge_var_likelihood.m`, line 95: `NumberOfObservations = dataset_.nobs;`. `dynare_estimation_init.m` (line 479) asks `makedataset` for `dsge_varlag` observations more than `nobs`, before `first_obs`. `var_sample_moments.m` starts at `dataset_.dates(1)+nlag`, so `mYY`, `mYX` and `mXX` are sums over `nobs` periods. In the last formula (line 263) the determinant is multiplied by the larger number and the trace has the sum of the smaller one. The number also enters every term of the likelihood with a finite weight (lines 229-259) and the condition for a proper prior (line 123).

## Proposed fix
```diff
--- a/matlab/estimation/dsge_var_likelihood.m
+++ b/matlab/estimation/dsge_var_likelihood.m
@@ -92,7 +92,7 @@
 NumberOfObservedVariables = dataset_.vobs;
 
 % Get the number of observations.
-NumberOfObservations = dataset_.nobs;
+NumberOfObservations = dataset_.nobs - options_.dsge_varlag; % dataset_ also has the initial observations of the VAR, which are not in mYY, mYX and mXX
 
 
 % Get the number of lags in the VAR model.
@@ -125,7 +125,7 @@
     exit_flag = 0;
     info(1) = 51;
     info(2)=dsge_prior_weight;
-    info(3)=(NumberOfParameters+NumberOfObservedVariables)/dataset_.nobs;
+    info(3)=(NumberOfParameters+NumberOfObservedVariables)/NumberOfObservations;
     info(4)=abs(NumberOfObservations*dsge_prior_weight-(NumberOfParameters+NumberOfObservedVariables));
     return
 end
```

With the patch:

```
== dsge_var_t
LAGS=4: observations in the sums 100, NumberOfObservations in dsge_var_likelihood 104
  log likelihood by dsge_var_likelihood -257.470582, sum of the normal log densities -257.470582
```
