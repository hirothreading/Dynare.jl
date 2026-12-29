# `osr(analytic_derivation)` minimizes another objective: another optimum when a target variable has a steady state other than zero

## Summary
Without the option, `osr` minimizes the weighted *variances* of the target variables. With `analytic_derivation` it minimizes the weighted second moments about zero, `Var(y) + E(y)*E(y)'`. The optimal parameters differ if the steady state of a target variable depends on them, and the value reported is not comparable. Besides, the option stops with a model declared by `model;`.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare osr_level`, with `-DANALYTIC=1` for the option and `-DNONLINEAR=1` for `model;`:

```
// OSR with and without analytic_derivation, in a linear model with constants: the steady state of inflation depends on the rule.
//   ANALYTIC=1 adds the option. NONLINEAR=1 declares the same model with model; in the place of model(linear);
@#ifndef ANALYTIC
@#define ANALYTIC = 0
@#endif
@#ifndef NONLINEAR
@#define NONLINEAR = 0
@#endif
var y inflation r;
varexo y_ inf_;
parameters delta sigma alpha kappa gammax0 gammac0;
delta = 0.44; kappa = 0.18; alpha = 0.48; sigma = -0.06; gammax0 = 0.2; gammac0 = 1.5;
@#if NONLINEAR
model;
@#else
model(linear);
@#endif
y = delta*y(-1) + (1-delta)*y(+1) + sigma*(r - inflation(+1) - 1) + y_;
inflation = alpha*inflation(-1) + (1-alpha)*inflation(+1) + kappa*(y - 0.5) + inf_;
r = 1 + gammax0*y(-1) + gammac0*inflation(-1) + 8*y_ + 3*inf_;
end;
initval;
y = 0.5; inflation = -0.2; r = 0.8;
end;
shocks;
var y_; stderr 0.63;
var inf_; stderr 0.4;
end;
steady;
optim_weights;
inflation 1;
y 1;
end;
osr_params gammax0 gammac0;
verbatim;
W = M_.osr.variable_weights; iv = M_.osr.variable_indices; start = M_.params;
end;
@#if ANALYTIC
osr(order=1, irf=0, nograph, noprint, silent_optimizer, analytic_derivation) inflation y;
@#else
osr(order=1, irf=0, nograph, noprint, silent_optimizer) inflation y;
@#endif
verbatim;
V = oo_.var;       % the variances of inflation and y at the end of the search
fprintf('CHECK ANALYTIC=@{ANALYTIC}: gammax0 = %.4f, gammac0 = %.4f; objective reported %.6f; variance of inflation + variance of y %.6f\n', ...
        oo_.osr.optim_params.gammax0, oo_.osr.optim_params.gammac0, oo_.osr.objective_function, V(1,1) + V(2,2));
end;
```

Output (the prefix `CHECK` of each line is left out):

```
== osr_level
ANALYTIC=0: gammax0 = 9.3101, gammac0 = 10.1556; objective reported 0.580652; variance of inflation + variance of y 0.580652
== osr_level -DANALYTIC=1
ANALYTIC=1: gammax0 = 3.0585, gammac0 = 8.1169; objective reported 0.930855; variance of inflation + variance of y 0.634684
== osr_level -DANALYTIC=1 -DNONLINEAR=1
ERROR: Undefined function 'osr_level.dynamic_g2' for input arguments of type 'double'.
  in get_perturbation_params_derivs line 547
  in objective line 71
  in run line 134
```

## Analysis
`matlab/+osr/objective.m`. Line 67 (without the option): `vx = osr.get_variance_of_endogenous_variables(...)`. Lines 74-79 (with it):

```matlab
        vx = pruned_state_space.Var_y + pruned_state_space.E_y*pruned_state_space.E_y';
        dE_yy = pruned_state_space.dVar_y;
        for jp=1:length(i_params)
            dE_yy(:,:,jp) = dE_yy(:,:,jp) + pruned_state_space.dE_y(:,jp)*pruned_state_space.E_y' + pruned_state_space.E_y*pruned_state_space.dE_y(:,jp)';
        end
```

The manual says that the variables are "automatically demeaned so that the centered second moments are minimized" (`osr`), which is what the code does without the option. In the output, the parameters found with the option give a larger sum of variances than those found without.

The stop with `model;`: `get_perturbation_params_derivs.m`, line 547, evaluates `dynamic_g2`, which the preprocessor does not write for `osr(order=1, analytic_derivation)` unless another command asks for second derivatives. No patch for this one.

## Proposed fix
```diff
--- a/matlab/+osr/objective.m
+++ b/matlab/+osr/objective.m
@@ -71,11 +71,8 @@
         oo_.dr.derivs = identification.get_perturbation_params_derivs(M_, options_, [], oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state, i_params, [], [], 0); %analytic derivatives of perturbation matrices
 
         pruned_state_space = pruned_SS.pruned_state_space_system(M_, options_, oo_.dr, i_var, 0, 0, 1);
-        vx = pruned_state_space.Var_y + pruned_state_space.E_y*pruned_state_space.E_y';
+        vx = pruned_state_space.Var_y; % the variances, as without analytic_derivation
         dE_yy = pruned_state_space.dVar_y;
-        for jp=1:length(i_params)
-            dE_yy(:,:,jp) = dE_yy(:,:,jp) + pruned_state_space.dE_y(:,jp)*pruned_state_space.E_y' + pruned_state_space.E_y*pruned_state_space.dE_y(:,jp)';
-        end
 
         model_moments_params_derivs = reshape(dE_yy,length(i_var)^2,totparam_nbr);
```

With the patch:

```
== osr_level -DANALYTIC=1
ANALYTIC=1: gammax0 = 9.3102, gammac0 = 10.1558; objective reported 0.580652; variance of inflation + variance of y 0.580652
```
