# Particle filter: the likelihood is wrong with `resampling_method=stratified` and with `resampling=generic`

## Summary
Two of the documented choices give a likelihood that has nothing to do with the model, without a message. On a (nearly) linear model, where the Kalman filter gives the exact value, they are off by 15 to 90 log points; the default (systematic resampling, Kitagawa's method) is right.

The faults are entries 377, 382 and 386 of the bug list of pydynare, a Python port of Dynare (`DYNARE_BUGS.md` in github.com/harry-jackson/pydynare), found there under Octave. They are confirmed here with MATLAB and the exact likelihood.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare resampling`:

```
// The particle filter (filter_algorithm = sis) with each resampling option, on a model that is linear up to terms of 1e-7: the
// Kalman filter gives the exact log likelihood.
var y c x z;
varexo e u;
parameters rho;
rho = 0.9;
model;
x = rho*x(-1) + e;
z = 0.5*z(-1) + u;
y = x + z + 1e-7*x^2;
c = x - 0.5*z + 1e-7*z(+1)^2;
end;
steady_state_model;
x = 0; z = 0; y = 0; c = 0;
end;
varobs y c;
shocks;
var e; stderr 0.5;
var u; stderr 0.5;
var y; stderr 0.5;
var c; stderr 0.5;
end;
stoch_simul(order=1, periods=200, irf=0, nomoments, noprint);
verbatim;
[~, i] = ismember(options_.varobs, M_.endo_names);
writetable(array2table(oo_.endo_simul(i, :)', 'VariableNames', options_.varobs), 'data1.csv');
end;
estimated_params;
rho, 0.9, beta_pdf, 0.85, 0.05;
end;
estimation(datafile='data1.csv', nobs=100, order=2, filter_algorithm=sis, number_of_particles=2000, mode_compute=0, mh_replic=0, cova_compute=0, plot_priors=0, nograph);
verbatim;
strat = 'o.particle.resampling.method.kitagawa = false; o.particle.resampling.method.stratified = true;';
gen = 'o.particle.resampling.status.systematic = false; o.particle.resampling.status.generic = true;';
none = 'o.particle.resampling.status.systematic = false; o.particle.resampling.status.none = true;';
cases = {'resampling=systematic, resampling_method=kitagawa (default)', ''
         'resampling=systematic, resampling_method=stratified', strat
         '  the same with 10000 particles', [strat 'o.particle.number_of_particles = 10000;']
         'resampling=generic, resampling_method=kitagawa', gen
         '  the same with 10000 particles', [gen 'o.particle.number_of_particles = 10000;']
         'resampling=generic, resampling_threshold=1', [gen 'o.particle.resampling.threshold = 1;']};
compare_filters(cases, M_, options_, estim_params_, bayestopt_, oo_);
end;
```

```matlab
function compare_filters(cases, M_, options_, estim_params_, bayestopt_, oo_)
% The log likelihood of the nonlinear filters against the Kalman filter's, for a model that is linear up to terms of 1e-7, so that
% the Kalman filter gives the exact likelihood. cases: {description, changes of the structure o = options_; ...}
[dataset_, dataset_info] = makedataset(options_);
options_ = select_qz_criterium_value(options_);
bounds = prior_bounds(bayestopt_, options_.prior_trunc);
x = get_all_parameters(estim_params_, M_);
prior = priordens(x, bayestopt_.pshape, bayestopt_.p6, bayestopt_.p7, bayestopt_.p3, bayestopt_.p4);
arguments = {M_, estim_params_, bayestopt_, bounds, oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state};
o = options_; o.order = 1;
fprintf('CHECK %-62s %10.3f\n', 'Kalman filter (order = 1)', -dsge_likelihood(x, dataset_, dataset_info, o, arguments{:}) - prior);
for k = 1:size(cases, 1)
    o = options_;
    eval(cases{k, 2});
    fprintf('CHECK %-62s %10.3f\n', cases{k, 1}, -non_linear_dsge_likelihood(x, dataset_, dataset_info, o, arguments{:}) - prior);
end
end
```

Output (the prefix `CHECK` of each line is left out):

```
== resampling
Kalman filter (order = 1)                                        -218.108
resampling=systematic, resampling_method=kitagawa (default)      -218.791
resampling=systematic, resampling_method=stratified              -306.322
  the same with 10000 particles                                  -285.678
resampling=generic, resampling_method=kitagawa                   -238.552
  the same with 10000 particles                                  -240.605
resampling=generic, resampling_threshold=1                       -233.163
```

## Analysis
1. **Stratified resampling.** `matlab/nonlinear-filters/traditional_resampling.m`, line 60:

```matlab
    randvec = fliplr(cumprod(noise.^(1./(number_of_particles:-1:1))));
```

`noise` is a column (`resample.m` passes `rand(size(weights))`) and the exponent is a row, so the result is a matrix with `number_of_particles^2` elements. Line 74 then reads `randvec(i)`, the first column of it, which is `cumprod(noise)`: numbers that go to zero after a few terms. Nearly all the new particles are copies of the first ones. (The matrix also takes 3 GB for 20000 particles.)

2. **Generic resampling.** `matlab/nonlinear-filters/sequential_importance_particle_filter.m`, lines 113-127: the particles of the next period are stored if the filter resamples, or if `resampling=none`. With `resampling=generic`, in a period where the filter does not resample, neither branch runs: the states stay those of the period before.

3. **Its threshold.** Line 113 compares the effective number of particles with `threshold*sample_size`, where `sample_size` is the number of observations (line 45). The manual says: "less than this number times the total number of particles". `gaussian_filter.m`, line 123, has the same.

## Proposed fix
For the first point, one draw in each of the `n` strata, as the comments and the unit test in the file describe:

```diff
--- a/matlab/nonlinear-filters/traditional_resampling.m
+++ b/matlab/nonlinear-filters/traditional_resampling.m
@@ -57,7 +57,7 @@
 if kitagawa_resampling
     randvec = (transpose(1:number_of_particles)-1+noise(:))/number_of_particles ;
 else
-    randvec = fliplr(cumprod(noise.^(1./(number_of_particles:-1:1))));
+    randvec = (transpose(1:number_of_particles)-1+noise(:))/number_of_particles ; % one uniform draw in each of the strata
 end
 
 % Start at the bottom of the CDF
--- a/matlab/nonlinear-filters/sequential_importance_particle_filter.m
+++ b/matlab/nonlinear-filters/sequential_importance_particle_filter.m
@@ -110,7 +110,7 @@
     wtilde = weights.*exp(lnw-dfac);
     lik(t) = log(sum(wtilde))+dfac;
     weights = wtilde/sum(wtilde);
-    if (ParticleOptions.resampling.status.generic && neff(weights)<ParticleOptions.resampling.threshold*sample_size) || ParticleOptions.resampling.status.systematic
+    if (ParticleOptions.resampling.status.generic && neff(weights)<ParticleOptions.resampling.threshold*number_of_particles) || ParticleOptions.resampling.status.systematic
         if ParticleOptions.pruning
             temp = resample([tmp(ReducedForm.mf0,:)' tmp_(mf0_,:)'],weights',ParticleOptions);
             StateVectors = temp(:,1:number_of_state_variables)';
@@ -119,7 +119,7 @@
             StateVectors = resample(tmp(ReducedForm.mf0,:)',weights',ParticleOptions)';
         end
         weights = ones(1,number_of_particles)/number_of_particles;
-    elseif ParticleOptions.resampling.status.none
+    else
         StateVectors = tmp(ReducedForm.mf0,:);
         if ParticleOptions.pruning
             StateVectors_ = tmp_(mf0_,:);
--- a/matlab/nonlinear-filters/gaussian_filter.m
+++ b/matlab/nonlinear-filters/gaussian_filter.m
@@ -120,7 +120,7 @@
     lik(t) = log(SumSampleWeights);
     SampleWeights = SampleWeights./SumSampleWeights;
     if not(ParticleOptions.distribution_approximation.cubature || ParticleOptions.distribution_approximation.unscented)
-        if (ParticleOptions.resampling.status.generic && neff(SampleWeights)<ParticleOptions.resampling.threshold*sample_size) || ParticleOptions.resampling.status.systematic
+        if (ParticleOptions.resampling.status.generic && neff(SampleWeights)<ParticleOptions.resampling.threshold*number_of_particles) || ParticleOptions.resampling.status.systematic
             StateParticles = resample(StateParticles', SampleWeights, ParticleOptions)';
             SampleWeights = ones(number_of_particles, 1)/number_of_particles;
         end
```

With the patch:

```
== resampling
Kalman filter (order = 1)                                        -218.108
resampling=systematic, resampling_method=kitagawa (default)      -218.791
resampling=systematic, resampling_method=stratified              -219.799
  the same with 10000 particles                                  -218.454
resampling=generic, resampling_method=kitagawa                   -218.342
  the same with 10000 particles                                  -217.989
resampling=generic, resampling_threshold=1                       -218.791
```
