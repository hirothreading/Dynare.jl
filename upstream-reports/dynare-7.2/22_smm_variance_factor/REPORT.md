# SMM: the standard errors ignore the simulation error, and the J statistic is multiplied by `1 + 1/simulation_multiple` where it should be divided

## Summary
The moments of SMM come from a simulation of `simulation_multiple` times the length of the data, which adds `1/simulation_multiple` to the variance of the distance between the moments of the data and of the model. Dynare computes the factor `1 + 1/simulation_multiple`, but

- the standard errors never use it (a field name is wrong), so they are too small; and the line that would use it would make them smaller still;
- the J statistic is multiplied by it, so the test rejects too often.

With the default `simulation_multiple=7` the standard errors are 6 to 7 % too small and the J statistic 31 % too large; with 1, 29 % and four times.

The first part is entry 454 of the bug list of pydynare, a Python port of Dynare (`DYNARE_BUGS.md` in github.com/harry-jackson/pydynare).

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare smm_factor`, `dynare smm_factor -DMULTIPLE=5` and `dynare smm_factor -DGMM`: 300 samples simulated from the model at the true parameters, each estimated with its own simulated series. The standard deviation of the 300 estimates should be close to the standard errors reported. GMM, which has no simulation, shows what is due to the length of the sample.

```
// A Monte Carlo experiment on the standard errors and the J statistic of SMM. The data are simulated at the true parameters, in 300 samples
// of 1000 periods; each sample is estimated with its own simulated series (another seed) and with simulation_multiple = MULTIPLE (1 by default). -DGMM: the same with GMM.
// The J statistic should have mean 1 (its degrees of freedom) and exceed the 5% critical value in 5% of the samples.
@#ifndef MULTIPLE
@#define MULTIPLE = 1
@#endif
@#ifdef GMM
@#define METHOD = "GMM"
@#else
@#define METHOD = "SMM"
@#endif
var y x;
varobs y;
varexo e;
parameters rho;
rho = 0.5;
model(linear);
y = rho*y(-1) + e;
x = 0.3*y;
end;
shocks;
var e; stderr 1;
end;
verbatim;
rng(1); T = 1000; R = 300;
end;
estimated_params;
rho, 0.5, -0.9, 0.9;
stderr e, 1, 0.1, 3;
end;
matched_moments;
y*y;
y*y(-1);
y*y(-2);
end;
verbatim;
J = NaN(R, 1); estimate = NaN(R, 2); se = NaN(R, 2);
for r = 1:R
    z = filter(1, [1 -0.5], randn(T+100, 1));      % the data: another sample of the model at the true parameters
    writetable(table(z(101:end), 'VariableNames', {'y'}), 'mc_data.csv');
    % what the preprocessor writes for method_of_moments(mom_method=@{METHOD}, datafile='mc_data.csv', order=1, mode_compute=4, silent_optimizer, nograph,
    %   bartlett_kernel_lag=5, weighting_matrix=['DIAGONAL','OPTIMAL'], simulation_multiple=@{MULTIPLE}, burnin=100, seed=r), with another seed for each sample
    o = struct('datafile', 'mc_data.csv', 'order', 1, 'mode_compute', 4, 'silent_optimizer', true, 'nograph', true);
    o.mom = struct('mom_method', '@{METHOD}', 'bartlett_kernel_lag', 5, 'weighting_matrix', {{'DIAGONAL'; 'OPTIMAL'}});
@#if METHOD == "SMM"
    o.mom.simulation_multiple = @{MULTIPLE}; o.mom.burnin = 100; o.mom.seed = r;
@#endif
    result = mom.run(bayestopt_, options_, oo_, estim_params_, M_, o);
    m = result.mom.(lower('@{METHOD}_mode')); q = result.mom.(lower('@{METHOD}_std_at_mode'));
    estimate(r, :) = [m.parameters.rho, m.shocks_std.e];
    se(r, :) = [q.parameters.rho, q.shocks_std.e];
    J(r) = result.mom.J_test.j_stat;
end
@#if METHOD == "SMM"
fprintf('CHECK SMM, simulation_multiple = @{MULTIPLE}, sqrt(1 + 1/simulation_multiple) = %.3f, %d samples of %d periods\n', sqrt(1 + 1/@{MULTIPLE}), R, T);
@#else
fprintf('CHECK GMM, %d samples of %d periods\n', R, T);
@#endif
fprintf('CHECK   rho:      standard deviation of the estimates %.4f, mean of the standard errors reported %.4f, ratio %.3f\n', std(estimate(:,1)), mean(se(:,1)), std(estimate(:,1))/mean(se(:,1)));
fprintf('CHECK   stderr e: standard deviation of the estimates %.4f, mean of the standard errors reported %.4f, ratio %.3f\n', std(estimate(:,2)), mean(se(:,2)), std(estimate(:,2))/mean(se(:,2)));
fprintf('CHECK   J statistic: mean %.3f (degrees of freedom: 1), above the 5%% critical value in %.1f%% of the samples\n', mean(J), 100*mean(J > 3.8415));
end;
```

Output (the prefix `CHECK` of each line is left out):

```
== smm_factor
SMM, simulation_multiple = 1, sqrt(1 + 1/simulation_multiple) = 1.414, 300 samples of 1000 periods
  rho:      standard deviation of the estimates 0.0390, mean of the standard errors reported 0.0268, ratio 1.454
  stderr e: standard deviation of the estimates 0.0324, mean of the standard errors reported 0.0239, ratio 1.357
  J statistic: mean 3.084 (degrees of freedom: 1), above the 5% critical value in 27.7% of the samples
== smm_factor -DMULTIPLE=5
SMM, simulation_multiple = 5, sqrt(1 + 1/simulation_multiple) = 1.095, 300 samples of 1000 periods
  rho:      standard deviation of the estimates 0.0301, mean of the standard errors reported 0.0269, ratio 1.121
  stderr e: standard deviation of the estimates 0.0240, mean of the standard errors reported 0.0238, ratio 1.008
  J statistic: mean 1.093 (degrees of freedom: 1), above the 5% critical value in 5.0% of the samples
== smm_factor -DGMM
GMM, 300 samples of 1000 periods
  rho:      standard deviation of the estimates 0.0276, mean of the standard errors reported 0.0269, ratio 1.027
  stderr e: standard deviation of the estimates 0.0214, mean of the standard errors reported 0.0238, ratio 0.899
  J statistic: mean 0.813 (degrees of freedom: 1), above the 5% critical value in 3.0% of the samples
```

## Analysis
With moments of the data `m_T`, simulated moments `m_S` (`S = tau*T`) and `Omega` the long-run variance of the moments, the variance of `sqrt(T)*(m_T - m_S)` is `(1+1/tau)*Omega` (Duffie and Singleton, 1993; Lee and Ingram, 1991). So with `W = inv(Omega)` the covariance matrix of the estimates is `(1+1/tau)*inv(D'*W*D)/T`, and the statistic that has a chi-squared distribution is `T*Q/(1+1/tau)`.

- `matlab/+mom/standard_errors.m`, lines 112-115:

```matlab
T = options_mom_.nobs;
if isfield(options_mom_,'variance_correction_factor')
    T = T*options_mom_.variance_correction_factor;
end
```

`run.m` (line 459) stores the factor in `options_mom_.mom.variance_correction_factor`, so the test is never true. The covariance matrix is divided by `T`: the factor must divide `T`, not multiply it.

- `matlab/+mom/Jtest.m`, line 68: `J_test.j_stat = options_mom_.nobs*variance_correction_factor*fval/...`

## Proposed fix
```diff
--- a/matlab/+mom/standard_errors.m
+++ b/matlab/+mom/standard_errors.m
@@ -110,8 +110,8 @@
     end
 end
 T = options_mom_.nobs;
-if isfield(options_mom_,'variance_correction_factor')
-    T = T*options_mom_.variance_correction_factor;
+if strcmp(options_mom_.mom.mom_method,'SMM')
+    T = T/options_mom_.mom.variance_correction_factor; % the simulated moments add 1/simulation_multiple to the variance
 end
 WW = weighting_info.Sw'*weighting_info.Sw;
 if weighting_info.Woptflag
--- a/matlab/+mom/Jtest.m
+++ b/matlab/+mom/Jtest.m
@@ -65,7 +65,7 @@
     elseif strcmp(options_mom_.mom.mom_method,'GMM')
         variance_correction_factor = 1;
     end
-    J_test.j_stat          = options_mom_.nobs*variance_correction_factor*fval/options_mom_.mom.weighting_matrix_scaling_factor;
+    J_test.j_stat          = options_mom_.nobs/variance_correction_factor*fval/options_mom_.mom.weighting_matrix_scaling_factor;
     J_test.degrees_freedom = length(model_moments)-length(xparam);
     J_test.p_val           = 1-chi2cdf(J_test.j_stat, J_test.degrees_freedom);
     fprintf('\nValue of J-test statistic: %f\n',J_test.j_stat);
```

With the patch:

```
== smm_factor
SMM, simulation_multiple = 1, sqrt(1 + 1/simulation_multiple) = 1.414, 300 samples of 1000 periods
  rho:      standard deviation of the estimates 0.0390, mean of the standard errors reported 0.0380, ratio 1.028
  stderr e: standard deviation of the estimates 0.0324, mean of the standard errors reported 0.0337, ratio 0.960
  J statistic: mean 0.771 (degrees of freedom: 1), above the 5% critical value in 2.0% of the samples
== smm_factor -DMULTIPLE=5
SMM, simulation_multiple = 5, sqrt(1 + 1/simulation_multiple) = 1.095, 300 samples of 1000 periods
  rho:      standard deviation of the estimates 0.0301, mean of the standard errors reported 0.0294, ratio 1.023
  stderr e: standard deviation of the estimates 0.0240, mean of the standard errors reported 0.0261, ratio 0.920
  J statistic: mean 0.759 (degrees of freedom: 1), above the 5% critical value in 2.0% of the samples
```
