# GMM with `analytic_standard_errors`: wrong standard errors when the steady state sets a parameter that is not estimated, and a stop when it sets an estimated one

## Summary
If the `steady_state_model` block computes a parameter from an estimated one, the analytic derivatives hold it constant and the standard errors are wrong, without a message. `run.m` tests only whether the block changes the *estimated* parameters. When it does, the command switches to finite differences and stops with `Unrecognized field name "dynatol"`.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare gmm_steady` (the block sets `a`, not estimated) and `dynare gmm_steady -DCASE=2` (`a` is estimated too).

```
// Standard errors of GMM, analytic and by finite differences, when the steady_state_model block sets the parameter a from rho.
// CASE=1: only rho is estimated (and a standard error). CASE=2: a is estimated too, so the block changes an estimated parameter.
@#ifndef CASE
@#define CASE = 1
@#endif
var y c;
varobs y c;
varexo e u;
parameters rho a;
rho = 0.8; a = 0.48;
model(linear);
y = rho*y(-1) + e;
c = a*y + 0.3*c(-1) + u;
end;
steady_state_model;
a = 0.6*rho;
y = 0;
c = 0;
end;
shocks;
var e; stderr 1;
var u; stderr 2;
end;
verbatim;
t = (1:60)';
writetable(table(sin(t) + 0.3*cos(2.1*t), cos(1.7*t) + 0.5*sin(t), 'VariableNames', {'y', 'c'}), 'data2.csv');
end;
estimated_params;
rho, 0.8, 0, 0.99;
stderr u, 1.5, 0, 10;
@#if CASE == 2
a, 0.5, 0, 1;
@#endif
end;
matched_moments;
y*y; c*c; y*c(-1); y*c;
end;
method_of_moments(mom_method=GMM, datafile='data2.csv', mode_compute=0, nograph);
verbatim;
numerical = oo_.mom.gmm_std_at_mode;
end;
method_of_moments(mom_method=GMM, datafile='data2.csv', mode_compute=0, nograph, analytic_standard_errors);
verbatim;
analytic = oo_.mom.gmm_std_at_mode;
fprintf('CHECK standard error of rho:      analytic %.6f, finite differences %.6f\n', analytic.parameters.rho, numerical.parameters.rho);
fprintf('CHECK standard error of stderr u: analytic %.6f, finite differences %.6f\n', analytic.shocks_std.u, numerical.shocks_std.u);
end;
```

Output (the prefix `CHECK` of each line is left out):

```
== gmm_steady
standard error of rho:      analytic 0.020354, finite differences 0.007693
standard error of stderr u: analytic 0.068899, finite differences 0.025364
== gmm_steady -DCASE=2
ERROR: Unrecognized field name "dynatol".
  in fjaco line 34
  in get_perturbation_params_derivs line 438
  in objective_function line 165
```

## Analysis
1. `matlab/+mom/run.m`, lines 495-504, relies on `check_steady_state_changes_parameters.m`, which compares only `M_.params(estim_params_.param_vals(:,1))`. The derivatives need the test of `dynare_estimation_init.m` (lines 420-450), which compares all the parameters and switches to `analytic_derivation_mode=-2` if any changes. The test of `run.m` also leaves out `analytic_jacobian`, which needs the same derivatives.

2. In mode -2 `get_perturbation_params_derivs.m` calls `fjaco.m`, which reads `options_.dynatol.x` (line 34). `options_mom_` has no field `dynatol`.

## Proposed fix
In case 2 `a` has no effect of its own, so its standard error does not exist and both methods give `NaN`; the command now runs to the end.

```diff
--- a/matlab/+mom/run.m
+++ b/matlab/+mom/run.m
@@ -497,9 +497,17 @@
     fprintf('\nThe steady state at the initial parameters cannot be computed.\n');
     print_info(info, 0, options_mom_);
 end
-if steady_state_changes_parameters && strcmp(options_mom_.mom.mom_method,'GMM') && options_mom_.mom.analytic_standard_errors
+analytic_derivatives = strcmp(options_mom_.mom.mom_method,'GMM') && (options_mom_.mom.analytic_standard_errors || options_mom_.mom.analytic_jacobian);
+if analytic_derivatives && ~steady_state_changes_parameters && estim_params_.np
+    % the steady state can also set parameters that are not estimated from estimated ones (the test of dynare_estimation_init.m)
+    M_local = M_;
+    M_local.params(estim_params_.param_vals(:,1)) = M_local.params(estim_params_.param_vals(:,1))*1.01;
+    [~, params_local] = evaluate_steady_state(oo_.steady_state,[oo_.exo_steady_state; oo_.exo_det_steady_state],M_local,options_mom_,steadystate_check_flag_vec(2));
+    steady_state_changes_parameters = any(params_local-M_local.params);
+end
+if steady_state_changes_parameters && analytic_derivatives
     fprintf('For analytical standard errors, the parameter-Jacobians of the dynamic model and of the steady-state will be computed numerically,\n');
-    fprintf('because the steady-state changes estimated parameters. Option ''analytic_derivation_mode'' reset to -2.');
+    fprintf('because the steady-state changes parameters. Option ''analytic_derivation_mode'' reset to -2.');
     options_mom_.analytic_derivation_mode = -2;
 end
 % display warning if some parameters are still NaN
--- a/matlab/+mom/default_option_mom_values.m
+++ b/matlab/+mom/default_option_mom_values.m
@@ -445,6 +445,7 @@
 % -------------------------------------------------------------------------
 options_mom_.mom.compute_derivs = false;   % flag to compute derivs in objective function (might change for GMM with either analytic_standard_errors or analytic_jacobian (dependent on optimizer))
 options_mom_.mom.vector_output = false;    % specifies whether the objective function returns a vector
+options_mom_.dynatol = options_.dynatol; % needed by get_perturbation_params_derivs.m with analytic_derivation_mode = -2
 options_mom_.analytic_derivation_mode = 0; % needed by get_perturbation_params_derivs.m, ie use efficient sylvester equation method to compute analytical derivatives as in Ratto & Iskrev (2012)
 options_mom_.initialize_estimated_parameters_with_the_prior_mode = 0; % needed by set_prior.m
 options_mom_.figures = options_.figures;   % needed by plot_priors.m
```

With the patch:

```
== gmm_steady
standard error of rho:      analytic 0.007693, finite differences 0.007693
standard error of stderr u: analytic 0.025364, finite differences 0.025364
== gmm_steady -DCASE=2
standard error of rho:      analytic NaN, finite differences NaN
standard error of stderr u: analytic NaN, finite differences NaN
```
