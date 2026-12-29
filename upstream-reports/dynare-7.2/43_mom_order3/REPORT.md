# `method_of_moments` stops at order 3 and with `k_order_solver` (`Unrecognized field name "verbosity"`), and in three other cases with an unrelated error

## Summary
`method_of_moments(order=3)`, and `k_order_solver` at order 2, stop at the first evaluation. A linear model with `order=2` stops with `Unrecognized field name "ghxx"`. `bandpass_filter` without values and a `weighting_matrix` file without the expected variable stop with errors about something else.

The first one is entry 884 of the bug list of pydynare (`DYNARE_BUGS.md` in github.com/harry-jackson/pydynare), found there under Octave (Dynare 6.5 runs these commands) and confirmed here with MATLAB.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare mom_errors -DCASE=0` (runs) to `-DCASE=5`:

```
// method_of_moments where it stops with an unrelated error:
//   CASE=1 GMM, order=3;  CASE=2 GMM, order=2 with k_order_solver;  CASE=3 GMM, order=2 with a linear model;  CASE=4 SMM, bandpass_filter without values;
//   CASE=5 weighting_matrix, a .mat file without the variable weighting_matrix;  CASE=0 GMM, order=2 (runs).
@#ifndef CASE
@#define CASE = 0
@#endif
var y c;
varobs y c;
varexo e u;
parameters rho a;
rho = 0.8; a = 0.5;
@#if CASE == 3
model(linear);
y = rho*y(-1) + e;
c = a*y + 0.3*c(-1) + u + 0*c(+1);
@#else
model;
y = rho*y(-1) + e;
c = a*y + 0.3*c(-1) + u + 0.05*y*c(+1);
@#endif
end;
steady_state_model;
y = 0; c = 0;
end;
shocks;
var e; stderr 0.3;
var u; stderr 0.2;
end;
verbatim;
t = (1:60)';
writetable(table(sin(t) + 0.3*cos(2.1*t), cos(1.7*t) + 0.5*sin(t), 'VariableNames', {'y', 'c'}), 'data2.csv');
W = eye(4); save('weights.mat', 'W');
end;
estimated_params;
rho, 0.8, 0, 0.99;
stderr u, 0.2, 0, 10;
end;
matched_moments;
y*y; c*c; y*c(-1); c;
end;
@#if CASE == 0
method_of_moments(mom_method=GMM, datafile='data2.csv', order=2, pruning, mode_compute=0, nograph);
@#endif
@#if CASE == 1
method_of_moments(mom_method=GMM, datafile='data2.csv', order=3, pruning, mode_compute=0, nograph);
@#endif
@#if CASE == 2
method_of_moments(mom_method=GMM, datafile='data2.csv', order=2, k_order_solver, pruning, mode_compute=0, nograph);
@#endif
@#if CASE == 3
method_of_moments(mom_method=GMM, datafile='data2.csv', order=2, pruning, mode_compute=0, nograph);
@#endif
@#if CASE == 4
method_of_moments(mom_method=SMM, datafile='data2.csv', order=1, bandpass_filter, mode_compute=0, nograph);
@#endif
@#if CASE == 5
method_of_moments(mom_method=GMM, datafile='data2.csv', order=1, weighting_matrix=['weights.mat'], mode_compute=0, nograph);
@#endif
verbatim;
fprintf('CHECK CASE @{CASE}: runs, objective %.6f\n', oo_.mom.Q);
end;
```

Output (the prefix `CHECK` of each line is left out):

```
== mom_errors -DCASE=0
CASE 0: runs, objective 0.053704
== mom_errors -DCASE=1
ERROR: Unrecognized field name "verbosity".
  in k_order_pert line 46
  in stochastic_solvers line 94
  in resol line 112
== mom_errors -DCASE=2
ERROR: Unrecognized field name "verbosity".
  in k_order_pert line 46
  in stochastic_solvers line 94
  in resol line 112
== mom_errors -DCASE=3
ERROR: Unrecognized field name "ghxx".
  in pruned_state_space_system line 292
  in objective_function line 169
  in run line 519
== mom_errors -DCASE=4
ERROR: Unrecognized field name "passband".
  in get_filtered_time_series line 36
  in run line 442
  in driver line 247
== mom_errors -DCASE=5
ERROR: Unrecognized function or variable 'weighting_matrix'.
  in mode_compute_gmm_smm line 96
  in run line 568
  in driver line 247
```

## Analysis
- **Cases 1 and 2**: `matlab/stochastic_solver/k_order_pert.m`, line 46, and the MEX file `k_order_perturbation` read `options_.verbosity`. `+mom/default_option_mom_values.m` doesn't set it in `options_mom_`.
- **Case 3**: for a linear model `stochastic_solvers.m` computes the first order only, and `pruned_state_space_system.m` (line 292) reads `dr.ghxx`. `stoch_simul` goes on at order 1 with a message.
- **Case 4**: `default_option_mom_values.m`, line 106, sets `options_mom_.bandpass.K` but not `passband`, which has a default in `default_option_values.m`.
- **Case 5**: `mode_compute_gmm_smm.m`, lines 91-95, expects `load(file,'weighting_matrix')` to raise an error when the variable is missing, to give its own message ("No matrix named 'weighting_matrix' could be found"). MATLAB only warns, and the next line fails.

## Proposed fix
For cases 1, 2 and 4.

```diff
--- a/matlab/+mom/default_option_mom_values.m
+++ b/matlab/+mom/default_option_mom_values.m
@@ -104,6 +104,7 @@
     options_mom_.hp_filter=0;
     options_mom_.one_sided_hp_filter=0;
     options_mom_.bandpass.K=12;
+    options_mom_.bandpass.passband=options_.bandpass.passband;
 elseif ~(isfield(options_mom_,'hp_filter') && options_mom_.hp_filter) && ~(isfield(options_mom_,'one_sided_hp_filter') && options_mom_.one_sided_hp_filter)  && ~(isfield(options_mom_,'bandpass') && options_mom_.bandpass.indicator)
     %default case, nothing to do
     options_mom_.hp_filter=0;
@@ -445,6 +446,7 @@
 % -------------------------------------------------------------------------
 options_mom_.mom.compute_derivs = false;   % flag to compute derivs in objective function (might change for GMM with either analytic_standard_errors or analytic_jacobian (dependent on optimizer))
 options_mom_.mom.vector_output = false;    % specifies whether the objective function returns a vector
+options_mom_.verbosity = options_.verbosity; % needed by k_order_perturbation and k_order_pert.m
 options_mom_.analytic_derivation_mode = 0; % needed by get_perturbation_params_derivs.m, ie use efficient sylvester equation method to compute analytical derivatives as in Ratto & Iskrev (2012)
 options_mom_.initialize_estimated_parameters_with_the_prior_mode = 0; % needed by set_prior.m
 options_mom_.figures = options_.figures;   % needed by plot_priors.m
```

With the patch:

```
== mom_errors -DCASE=1
CASE 1: runs, objective 0.053706
== mom_errors -DCASE=2
CASE 2: runs, objective 0.053704
== mom_errors -DCASE=4
CASE 4: runs, objective 0.054493
```
