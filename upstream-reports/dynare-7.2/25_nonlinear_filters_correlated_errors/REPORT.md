# Nonlinear filters: correlated measurement errors are not used correctly

## Summary
With a correlation between measurement errors, the filters `nlkf`, `gf`, `gmf` and `cpf` replace the covariance matrix `H = L*L'` by `L'*L` when the proposal uses cubature or Monte Carlo nodes, and `gf` and `gmf` use the square roots of the *elements* of `H` in the place of `L`. The likelihood is wrong without a message (with a negative covariance the square root is complex). With uncorrelated errors there is no fault.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare correlated_errors` (the function `compare_filters.m` computes the exact likelihood of a nearly linear model with the Kalman filter):

```
// The nonlinear filters with correlated measurement errors, on a model that is linear up to terms of 1e-7: the Kalman filter
// gives the exact log likelihood.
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
var y; stderr 1.5;
var c; stderr 1;
corr y, c = 0.7;
end;
stoch_simul(order=1, periods=200, irf=0, nomoments, noprint);
verbatim;
[~, i] = ismember(options_.varobs, M_.endo_names);
writetable(array2table(oo_.endo_simul(i, :)', 'VariableNames', options_.varobs), 'data1.csv');
end;
estimated_params;
rho, 0.9, beta_pdf, 0.85, 0.05;
end;
estimation(datafile='data1.csv', nobs=100, order=2, filter_algorithm=nlkf, mode_compute=0, mh_replic=0, cova_compute=0, plot_priors=0, nograph);
verbatim;
unsc = 'o.particle.proposal_approximation.cubature = false; o.particle.proposal_approximation.montecarlo = false; o.particle.proposal_approximation.unscented = true;';
cuba = 'o.particle.proposal_approximation.unscented = false; o.particle.proposal_approximation.montecarlo = false; o.particle.proposal_approximation.cubature = true;';
name = 'o.particle.filter_algorithm = "%s"; o.particle.algorithm = "%s";';
cases = {'nlkf, proposal_approximation=unscented (default)', unsc
         'nlkf, proposal_approximation=cubature', cuba
         'gf, proposal_approximation=unscented', [sprintf(name, 'gf', 'gaussian_filter') unsc]
         'gf, proposal_approximation=cubature', [sprintf(name, 'gf', 'gaussian_filter') cuba]
         'cpf, proposal_approximation=unscented, 5000 particles', [sprintf(name, 'cpf', 'conditional_particle_filter') unsc 'o.particle.number_of_particles = 5000;']
         'cpf, proposal_approximation=cubature, 5000 particles', [sprintf(name, 'cpf', 'conditional_particle_filter') cuba 'o.particle.number_of_particles = 5000;']};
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
== correlated_errors
Kalman filter (order = 1)                                        -275.279
nlkf, proposal_approximation=unscented (default)                 -276.358
nlkf, proposal_approximation=cubature                            -274.343
gf, proposal_approximation=unscented                             -459.705
gf, proposal_approximation=cubature                              -464.360
cpf, proposal_approximation=unscented, 5000 particles            -275.200
cpf, proposal_approximation=cubature, 5000 particles             -274.675
```

## Analysis
1. `matlab/nonlinear-filters/nonlinear_kalman_filter.m` line 114, `gaussian_filter_bank.m` line 79, `gaussian_mixture_filter_bank.m` line 86, `conditional_particle_filter.m` line 169:

```matlab
        big_mat = [dObserved  dState ; [H_lower_triangular_cholesky zeros(...)] ];
        [~, mat] = qr2(big_mat,0);
```

The covariance matrix that this factorizes is `big_mat'*big_mat`, so the block below `dObserved` must be the *upper* factor `L'`. With the lower one the sum has `L'*L`.

2. `gaussian_filter.m` line 147 and `gaussian_mixture_densities.m` line 54: `probability2(obs, sqrt(H), yt_t_1_i)`. The second argument is a Cholesky factor; `sqrt` works element by element.

## Proposed fix
`nlkf` and `gf` are approximations also in a linear model (their likelihood is a sum over few nodes), so they need not reach the exact value. What the patch should do is make cubature and unscented nodes agree where both are exact for the first two moments, as in `cpf` and `gf` below, and bring `gf` back to the size of the others.

```diff
--- a/matlab/nonlinear-filters/nonlinear_kalman_filter.m
+++ b/matlab/nonlinear-filters/nonlinear_kalman_filter.m
@@ -111,7 +111,7 @@
         PredictedObservedMean = sum(PredictedObservedMean,2);
         dState = bsxfun(@minus,tmp(mf0,:),PredictedStateMean)'.*sqrt(weights);
         dObserved = bsxfun(@minus,tmp(mf1,:),PredictedObservedMean)'.*sqrt(weights);
-        big_mat = [dObserved  dState ; [H_lower_triangular_cholesky zeros(number_of_observed_variables,number_of_state_variables)] ];
+        big_mat = [dObserved  dState ; [H_lower_triangular_cholesky' zeros(number_of_observed_variables,number_of_state_variables)] ];
         [~, mat] = qr2(big_mat,0);
         mat = mat';
         PredictedObservedVarianceSquareRoot = mat(1:number_of_observed_variables,1:number_of_observed_variables);
--- a/matlab/nonlinear-filters/gaussian_filter_bank.m
+++ b/matlab/nonlinear-filters/gaussian_filter_bank.m
@@ -76,7 +76,7 @@
     dState = bsxfun(@minus,tmp(mf0,:), PredictedStateMean)'.*sqrt(weights);
     dObserved = bsxfun(@minus, tmp(mf1,:), PredictedObservedMean)'.*sqrt(weights);
     PredictedStateVarianceSquareRoot = chol(dState'*dState)';
-    big_mat = [dObserved, dState ; H_lower_triangular_cholesky, zeros(number_of_observed_variables,number_of_state_variables)];
+    big_mat = [dObserved, dState ; H_lower_triangular_cholesky', zeros(number_of_observed_variables,number_of_state_variables)];
     [~, mat] = qr2(big_mat, 0);
     mat = mat';
     PredictedObservedVarianceSquareRoot = mat(1:number_of_observed_variables,1:number_of_observed_variables);
--- a/matlab/nonlinear-filters/gaussian_mixture_filter_bank.m
+++ b/matlab/nonlinear-filters/gaussian_mixture_filter_bank.m
@@ -83,7 +83,7 @@
     dState = (bsxfun(@minus, tmp(mf0,:), PredictedStateMean)').*sqrt(weights3);
     dObserved = (bsxfun(@minus, tmp(mf1,:), PredictedObservedMean)').*sqrt(weights3);
     PredictedStateVariance = dState'*dState;
-    big_mat = [dObserved,  dState ; H_lower_triangular_cholesky, zeros(number_of_observed_variables, number_of_state_variables)];
+    big_mat = [dObserved,  dState ; H_lower_triangular_cholesky', zeros(number_of_observed_variables, number_of_state_variables)];
     [~, mat] = qr2(big_mat, 0);
     mat = mat';
     PredictedObservedVarianceSquareRoot = mat(1:number_of_observed_variables, 1:number_of_observed_variables);
--- a/matlab/nonlinear-filters/conditional_particle_filter.m
+++ b/matlab/nonlinear-filters/conditional_particle_filter.m
@@ -166,7 +166,7 @@
     dState = bsxfun(@minus, tmp(mf0,:), PredictedStateMean)'.*sqrt(weights);
     dObserved = bsxfun(@minus, tmp(mf1,:), PredictedObservedMean)'.*sqrt(weights);
     PredictedStateVariance = dState*dState';
-    big_mat = [dObserved dState; H_lower_triangular_cholesky zeros(number_of_observed_variables,number_of_state_variables)];
+    big_mat = [dObserved dState; H_lower_triangular_cholesky' zeros(number_of_observed_variables,number_of_state_variables)];
     [~, mat] = qr2(big_mat,0);
     mat = mat';
     PredictedObservedVarianceSquareRoot = mat(1:number_of_observed_variables, 1:number_of_observed_variables);
--- a/matlab/nonlinear-filters/gaussian_filter.m
+++ b/matlab/nonlinear-filters/gaussian_filter.m
@@ -144,6 +144,6 @@
 
 % likelihood
 yt_t_1_i = measurement_equations(particles, ReducedForm, options_, M_);
-likelihood = probability2(obs, sqrt(H), yt_t_1_i);
+likelihood = probability2(obs, reduced_rank_cholesky(H)', yt_t_1_i);
 
 IncrementalWeights = likelihood.*prior./proposal;
--- a/matlab/nonlinear-filters/gaussian_mixture_densities.m
+++ b/matlab/nonlinear-filters/gaussian_mixture_densities.m
@@ -51,5 +51,5 @@
 yt_t_1_i = measurement_equations(StateParticles, ReducedForm, options_, M_);
 
 % likelihood
-likelihood = probability2(obs, sqrt(H), yt_t_1_i);
+likelihood = probability2(obs, reduced_rank_cholesky(H)', yt_t_1_i);
 IncrementalWeights = likelihood.*prior./proposal;
```

With the patch:

```
== correlated_errors
Kalman filter (order = 1)                                        -275.279
nlkf, proposal_approximation=unscented (default)                 -276.358
nlkf, proposal_approximation=cubature                            -277.529
gf, proposal_approximation=unscented                             -273.210
gf, proposal_approximation=cubature                              -273.210
cpf, proposal_approximation=unscented, 5000 particles            -275.200
cpf, proposal_approximation=cubature, 5000 particles             -275.200
```
