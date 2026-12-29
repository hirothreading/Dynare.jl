# `oo_.posterior.metropolis.Variance` leaves out the distance between the chains

## Summary
The covariance matrix that `GetPosteriorMeanVariance.m` computes from the draws of several chains (or of several files of a chain) is not the covariance matrix of the draws: the terms with the differences between the means of the files are missing. It is too small, and more so when the chains have not converged to the same distribution. The mean is right, and so is `oo_.posterior_variance`, which comes from another file.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare two_chains`, with a very small step so that the chains are far apart:

```
// oo_.posterior.metropolis.Variance against the covariance matrix of the same draws, with two chains that are far from having converged.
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
rho, 0.8, beta_pdf, 0.7, 0.1;
a, 0.5, normal_pdf, 0.5, 0.3;
end;
estimation(datafile='data1.csv', order=1, mode_compute=4, silent_optimizer, mh_replic=300, mh_nblocks=2, mh_drop=0.5, mh_jscale=0.02, mh_init_scale_factor=10, plot_priors=0, nodiagnostic, nograph);
verbatim;
draws = [];
for chain = 1:2
    f = load(sprintf('%s/metropolis/%s_mh1_blck%d.mat', M_.dname, M_.fname, chain));
    draws = [draws; f.x2(151:end, :)];
end
m = oo_.posterior.metropolis;
fprintf('CHECK draws kept: %d of each of 2 chains; means of rho in the chains: %.6f %.6f\n', size(draws, 1)/2, mean(draws(1:150, 1)), mean(draws(151:300, 1)));
fprintf('CHECK mean:     metropolis.mean     %.6f %.6f, of the draws %.6f %.6f\n', m.mean, mean(draws));
fprintf('CHECK variance: metropolis.Variance %.4e %.4e, of the draws %.4e %.4e\n', diag(m.Variance), var(draws, 1));
fprintf('CHECK the variance of rho in oo_.posterior_variance: %.4e\n', oo_.posterior_variance.parameters.rho);
end;
```

Output (the prefix `CHECK` of each line is left out):

```
== two_chains
draws kept: 150 of each of 2 chains; means of rho in the chains: 0.801798 0.793608
mean:     metropolis.mean     0.797703 0.454152, of the draws 0.797703 0.454152
variance: metropolis.Variance 1.7634e-05 1.5369e-05, of the draws 2.6020e-05 1.6148e-05
the variance of rho in oo_.posterior_variance: 2.6107e-05
```

## Analysis
`matlab/estimation/GetPosteriorMeanVariance.m`, lines 88-91:

```matlab
            %recursively compute mean and variance
            mean = (NbrKeptDraws*mean + sum(x2)')/(NbrKeptDraws+NbrKeptDrawsCurrentFile);
            x2Demeaned = bsxfun(@minus,x2,mean');
            variance = (NbrKeptDraws*variance + x2Demeaned'*x2Demeaned)/(NbrKeptDraws+NbrKeptDrawsCurrentFile);
```

`variance` is taken about the mean of the earlier draws. When the mean changes, the sum of squares of these draws about the new mean is larger by `NbrKeptDraws*(old_mean-mean)*(old_mean-mean)'`.

## Proposed fix
The patch also gives `sum` its dimension: with one kept draw in a file `sum(x2)` adds up the row (entry 98 of pydynare's `DYNARE_BUGS.md`).

```diff
--- a/matlab/estimation/GetPosteriorMeanVariance.m
+++ b/matlab/estimation/GetPosteriorMeanVariance.m
@@ -86,9 +86,10 @@
             end
             NbrKeptDrawsCurrentFile = size(x2,1);
             %recursively compute mean and variance
-            mean = (NbrKeptDraws*mean + sum(x2)')/(NbrKeptDraws+NbrKeptDrawsCurrentFile);
+            previous_mean = mean;
+            mean = (NbrKeptDraws*mean + sum(x2,1)')/(NbrKeptDraws+NbrKeptDrawsCurrentFile);
             x2Demeaned = bsxfun(@minus,x2,mean');
-            variance = (NbrKeptDraws*variance + x2Demeaned'*x2Demeaned)/(NbrKeptDraws+NbrKeptDrawsCurrentFile);
+            variance = (NbrKeptDraws*(variance + (previous_mean-mean)*(previous_mean-mean)') + x2Demeaned'*x2Demeaned)/(NbrKeptDraws+NbrKeptDrawsCurrentFile);
             NbrDrawsCurrentBlock = NbrDrawsCurrentBlock + NbrDrawsCurrentFile;
             NbrKeptDraws = NbrKeptDraws + NbrKeptDrawsCurrentFile;
         end
```

With the patch:

```
== two_chains
draws kept: 150 of each of 2 chains; means of rho in the chains: 0.801798 0.793608
mean:     metropolis.mean     0.797703 0.454152, of the draws 0.797703 0.454152
variance: metropolis.Variance 2.6020e-05 1.6148e-05, of the draws 2.6020e-05 1.6148e-05
the variance of rho in oo_.posterior_variance: 2.6107e-05
```
