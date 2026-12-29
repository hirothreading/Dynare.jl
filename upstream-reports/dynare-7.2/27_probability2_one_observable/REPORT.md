# Nonlinear filters `nlkf`, `gf` and `gmf`: the likelihood is wrong with a single observed variable

## Summary
`probability2.m` sums over the wrong dimension when there is one observed variable (or one state): it returns one number for all the nodes or particles in the place of one density each. The likelihood of the filters that use it is far off, without a message.

This fault is entry 385 of the bug list of pydynare, a Python port of Dynare (`DYNARE_BUGS.md` in github.com/harry-jackson/pydynare), found there under Octave. It is confirmed here with MATLAB.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare one_observable` (the function `compare_filters.m` computes the exact likelihood of a nearly linear model with the Kalman filter):

```
// The nonlinear filters with a single observed variable, on a model that is linear up to terms of 1e-7: the Kalman filter gives
// the exact log likelihood.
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
varobs y;
shocks;
var e; stderr 0.5;
var u; stderr 0.5;
var y; stderr 1.5;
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
name = 'o.particle.filter_algorithm = "%s"; o.particle.algorithm = "%s";';
cases = {'filter_algorithm=nlkf', ''
         'filter_algorithm=gf', sprintf(name, 'gf', 'gaussian_filter')
         'filter_algorithm=gmf', sprintf(name, 'gmf', 'gaussian_mixture_filter')
         'filter_algorithm=sis, 20000 particles', [sprintf(name, 'sis', 'sequential_importance_particle_filter') 'o.particle.number_of_particles = 20000;']};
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
== one_observable
Kalman filter (order = 1)                                        -163.660
filter_algorithm=nlkf                                            -518.723
filter_algorithm=gf                                              -292.785
filter_algorithm=gmf                                             -245.574
filter_algorithm=sis, 20000 particles                            -163.660
```

## Analysis
`matlab/nonlinear-filters/probability2.m`, line 33:

```matlab
density = exp(-0.5*sum(foo.*foo)')./abs((normfact*prod(diag(S)))) + 1e-99 ;
```

`foo` has one column per node. With one row, `sum(foo.*foo)` adds up the row.

## Proposed fix
The filters are approximations (their likelihood is a sum over few nodes), so a difference of a few points from the exact value remains.

```diff
--- a/matlab/nonlinear-filters/probability2.m
+++ b/matlab/nonlinear-filters/probability2.m
@@ -30,7 +30,7 @@
 dim = size(X,1) ;
 normfact = bsxfun(@power,(2*pi),(dim/2)) ;
 foo = S\(bsxfun(@minus,X,mu)) ;
-density = exp(-0.5*sum(foo.*foo)')./abs((normfact*prod(diag(S)))) + 1e-99 ;
+density = exp(-0.5*sum(foo.*foo,1)')./abs((normfact*prod(diag(S)))) + 1e-99 ;
 
 %@test:1
 %$ x=[2.3;0.34;0.87];
```

With the patch:

```
== one_observable
Kalman filter (order = 1)                                        -163.660
filter_algorithm=nlkf                                            -164.807
filter_algorithm=gf                                              -161.017
filter_algorithm=gmf                                             -164.538
filter_algorithm=sis, 20000 particles                            -163.660
```
