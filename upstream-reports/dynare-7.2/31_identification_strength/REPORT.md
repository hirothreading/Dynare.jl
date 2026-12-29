# Identification strength: wrong with `useautocorr=1` and simulated moments, and with `diffuse_filter`

## Summary
1. With `useautocorr=1` the strength based on simulated moments combines the Jacobian of the auto*correlations* with the covariance matrix of simulated auto*covariances*. The strength then depends on the units of the variables.
2. With `diffuse_filter` the asymptotic information matrix ignores that the initial variance of the filter depends on the parameters.

Neither gives a message.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare strength_units` and `dynare strength_units -DSCALE=10`: the same model with the variables in other units, which should not matter. `dynare strength_diffuse` and `dynare strength_diffuse -DDIFFUSE=1`: a stationary model, for which the diffuse filter starts from the unconditional variance too, so that the two information matrices should be the same.

```
// Identification strength from simulated autocorrelations (useautocorr=1). The two observed variables are measured in other units with
// SCALE=10: the autocorrelations, and the strength of rho and a, do not depend on the units.
@#ifndef SCALE
@#define SCALE = 1
@#endif
var y c;
varobs y c;
varexo e u;
parameters rho a;
rho = 0.8; a = 0.3;
model(linear);
y = rho*y(-1) + e;
c = a*c(-1) + u;
end;
shocks;
var e; stderr @{SCALE};
var u; stderr @{SCALE};
end;
steady;
identification(useautocorr=1, ar=2, periods=300, replic=2000, nograph);
verbatim;
r = load([M_.dname '/identification/' M_.fname '_identif.mat']);
s = r.ide_hess_point.ide_strength_dMOMENTS;
fprintf('CHECK SCALE=@{SCALE}: strength of stderr e %.4f, stderr u %.4f, rho %.4f, a %.4f\n', s);
end;
```

```
// The asymptotic information matrix of identification for a stationary model, with the initial variance of the Kalman filter
// computed from the unconditional variance (the default) and with diffuse_filter. The likelihood is the same one.
@#ifndef DIFFUSE
@#define DIFFUSE = 0
@#endif
var y c;
varobs y c;
varexo e u;
parameters rho a;
rho = 0.95; a = 0.3;
model(linear);
y = rho*y(-1) + e;
c = a*c(-1) + u;
end;
shocks;
var e; stderr 1;
var u; stderr 1;
end;
steady;
estimated_params;
rho, 0.95, beta_pdf, 0.9, 0.05;
a, 0.3, beta_pdf, 0.3, 0.1;
stderr e, 1, inv_gamma_pdf, 1, 2;
end;
set_dynare_seed(1);
@#if DIFFUSE
identification(parameter_set=calibration, periods=100, nograph, diffuse_filter);
@#else
identification(parameter_set=calibration, periods=100, nograph);
@#endif
verbatim;
r = load([M_.dname '/identification/' M_.fname '_identif.mat']);
H = r.ide_hess_point.AHess;
fprintf('CHECK DIFFUSE=@{DIFFUSE}: diagonal of the information matrix: stderr e %.4f, rho %.4f, a %.4f\n', diag(H));
end;
```

Output (the prefix `CHECK` of each line is left out):

```
== strength_units
SCALE=1: strength of stderr e 4.0444, stderr u 25.6804, rho 6.7340, a 3.2896
== strength_units -DSCALE=10
SCALE=10: strength of stderr e 0.0379, stderr u 0.3369, rho 0.0673, a 0.0329
== strength_diffuse
DIFFUSE=0: diagonal of the information matrix: stderr e 200.0000, rho 610.2161, a 109.2259
== strength_diffuse -DDIFFUSE=1
DIFFUSE=1: diagonal of the information matrix: stderr e 198.0000, rho 420.3411, a 109.0085
```

## Analysis
1. `matlab/+identification/simulated_moment_uncertainty.m`, line 97, always turns the simulated autocorrelations into autocovariances:

```matlab
        dum=[dum; vec(oo_.autocorr{i}.*(sd*sd'))];
```

`analysis.m` (lines 350-356) divides the rows of `si_dMOMENTS`, here derivatives of autocorrelations, by the standard deviations that come out.

2. `matlab/+identification/analysis.m`, lines 282-339, calls `dsge_likelihood` with `analytic_derivation=true`. `dsge_likelihood.m` computes the derivatives of the initial variance only `if options_.lik_init==1` (line 997); with the diffuse filter they stay at zero. `dynare_estimation_init.m` refuses this combination for `estimation` ("analytic derivation is incompatible with diffuse filter"). The manual (`periods`, `replic`) says that the simulated moments are used with the diffuse filter.

## Proposed fix
For the first point. For the second, `analysis.m` could use the simulated moments if `options_.lik_init > 2`, as the manual says; not in the patch.

```diff
--- a/matlab/+identification/simulated_moment_uncertainty.m
+++ b/matlab/+identification/simulated_moment_uncertainty.m
@@ -94,7 +94,11 @@
     dum=[oo_.mean; dyn_vech(oo_.var)];
     sd = sqrt(diag(oo_.var));
     for i=1:options_.ar
-        dum=[dum; vec(oo_.autocorr{i}.*(sd*sd'))];
+        if options_.options_ident.useautocorr % the moments are autocorrelations
+            dum=[dum; vec(oo_.autocorr{i})];
+        else
+            dum=[dum; vec(oo_.autocorr{i}.*(sd*sd'))];
+        end
     end
     mm(:,j)=dum(indx);
     [~, length_of_old_string] = wait_bar.run(j/replic,h,['Simulated moment uncertainty. Replic  ',int2str(j),'/',int2str(replic)], options_.console_mode, length_of_old_string);
```

With the patch:

```
== strength_units
SCALE=1: strength of stderr e 17.9620, stderr u 20.1880, rho 17.6696, a 4.6046
== strength_units -DSCALE=10
SCALE=10: strength of stderr e 17.9620, stderr u 20.1880, rho 17.6696, a 4.6046
```
