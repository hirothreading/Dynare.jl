# Particle filter with pruning at order 3: the initial state is counted three times

## Summary
With `filter_algorithm=sis`, `order=3` and `pruning`, each of the three components of the pruned state starts at the drawn initial state. Their sum, the state of the model, then starts at three times its deviation from the steady state. The likelihood of the first periods is wrong, without a message.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare pruning3` (the function `compare_filters.m` computes the exact likelihood of a nearly linear model with the Kalman filter):

```
// The particle filter (filter_algorithm = sis) with pruning at orders 2 and 3, on a model that is linear up to terms of 1e-7:
// the Kalman filter gives the exact log likelihood.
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
estimation(datafile='data1.csv', nobs=100, order=3, filter_algorithm=sis, number_of_particles=20000, mode_compute=0, mh_replic=0, cova_compute=0, plot_priors=0, nograph);
verbatim;
cases = {'order=2, without pruning', 'o.order = 2;'
         'order=2, with pruning', 'o.order = 2; o.particle.pruning = true; o.pruning = true;'
         'order=3, without pruning', ''
         'order=3, with pruning', 'o.particle.pruning = true; o.pruning = true;'
         '  the same with 80000 particles', 'o.particle.pruning = true; o.pruning = true; o.particle.number_of_particles = 80000;'};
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
== pruning3
Kalman filter (order = 1)                                        -218.108
order=2, without pruning                                         -218.303
order=2, with pruning                                            -218.303
order=3, without pruning                                         -218.303
order=3, with pruning                                            -218.960
  the same with 80000 particles                                  -218.818
```

## Analysis
`matlab/nonlinear-filters/sequential_importance_particle_filter.m`, line 82:

```matlab
        StateVectors_ = repmat(StateVectors,3,1);
```

`iterate_law_of_motion.m` subtracts the steady state from each of the three components and `local_state_space_iteration_3` adds the components up. At the start the first-order component should be the drawn state, and the two others zero in deviation from the steady state. In this linear model the pruned filter must give the same numbers as the filter without pruning, which uses the same random draws; at order 2 it does.

## Proposed fix
```diff
--- a/matlab/nonlinear-filters/sequential_importance_particle_filter.m
+++ b/matlab/nonlinear-filters/sequential_importance_particle_filter.m
@@ -79,7 +79,7 @@
         StateVectors_ = StateVectors;
         mf0_ = ReducedForm.mf0;
     elseif options_.order == 3
-        StateVectors_ = repmat(StateVectors,3,1);
+        StateVectors_ = [StateVectors; repmat(ReducedForm.state_variables_steady_state,2,number_of_particles)]; % the three components, in deviation from the steady state, sum to the state
         mf0_ = repmat(ReducedForm.mf0,1,3);
         mask2 = number_of_state_variables+1:2*number_of_state_variables;
         mask3 = 2*number_of_state_variables+1:3*number_of_state_variables;
```

With the patch:

```
== pruning3
Kalman filter (order = 1)                                        -218.108
order=2, without pruning                                         -218.303
order=2, with pruning                                            -218.303
order=3, without pruning                                         -218.303
order=3, with pruning                                            -218.303
  the same with 80000 particles                                  -218.024
```
