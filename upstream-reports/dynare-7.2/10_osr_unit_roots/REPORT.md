# `osr`: with two or more unit roots, a nonstationary variable with a weight gets a finite variance

## Summary
`get_variance_of_endogenous_variables.m` takes a variable for stationary when *any* of its loadings on the unit-root directions is zero; it must be *all* of them. With two unit roots or more, a random walk with a weight in `optim_weights` then gets a finite variance, and `osr` minimizes a loss that is infinite in truth.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare osr_unit_roots -DROOTS=1` and `dynare osr_unit_roots` (`ROOTS=2`). `r1`, which has a weight, is a random walk in both; `r2` is a second random walk without a weight.

```
// OSR with random walks among the weighted variables. r1 is a random walk, so the loss is infinite in every version.
// -DROOTS=1: r1 only; -DROOTS=2 (default): r1 and a second random walk r2, which has no weight.
// -DG0=0.5: a start at which the Taylor principle fails (indeterminacy).
@#ifndef ROOTS
@#define ROOTS=2
@#endif
@#ifndef G0
@#define G0=1.5
@#endif
@#ifndef WALK
@#define WALK=1
@#endif
var pi y i
@#if WALK
    r1
@#if ROOTS == 2
    r2
@#endif
@#endif
;
varexo e
@#if WALK
    e1
@#if ROOTS == 2
    e2
@#endif
@#endif
;
parameters g;
g = @{G0};
model(linear);
pi = 0.99*pi(+1) + 0.1*y + e;
y = y(+1) - (i - pi(+1));
i = g*pi;
@#if WALK
r1 = r1(-1) + e1;
@#if ROOTS == 2
r2 = r2(-1) + e2;
@#endif
@#endif
end;
shocks;
var e; stderr 1;
@#if WALK
var e1; stderr 1;
@#if ROOTS == 2
var e2; stderr 1;
@#endif
@#endif
end;
optim_weights;
pi 1;
y 1;
@#if WALK
r1 1;
@#endif
end;
osr_params g;
osr(order=1, irf=0, nograph, optim=('MaxIter', 3));

verbatim;
fprintf('CHECK objective at the end: %.6f, g = %.4f\n', oo_.osr.objective_function, oo_.osr.optim_params.g);
if @{WALK}
    fprintf('CHECK theoretical variance of r1 in stoch_simul: %g\n', oo_.var(strcmp('r1', M_.endo_names), strcmp('r1', M_.endo_names)));
end
end;
```

Output (the prefix `CHECK` of each line is left out; 1e8 is the penalty of an infinite or missing loss):

```
== ROOTS=1
objective at the end: 100000000.100000, g = 1.5000
theoretical variance of r1 in stoch_simul: Inf
== ROOTS=2
objective at the end: 2.652894, g = 1.0000
theoretical variance of r1 in stoch_simul: NaN
```

Adding an unweighted random walk turns the penalty into a finite loss of 2.65, while `stoch_simul` reports no variance (NaN) for `r1`.

## Analysis
`matlab/+osr/get_variance_of_endogenous_variables.m`, lines 44-45:

```matlab
if size(u,2) > 0
    i_stat = find(any(abs(ghx*u) < options_.schur_vec_tol,2)); %only set those variances of objective function for which variance is finite
```

`ghx*u` has one column per unit root.

## Proposed fix
```diff
--- a/matlab/+osr/get_variance_of_endogenous_variables.m	2026-12-28 00:52:45
+++ b/matlab/+osr/get_variance_of_endogenous_variables.m	2026-12-28 00:52:45
@@ -42,7 +42,7 @@
 [vx,u] = lyapunov_symm(A,B*M_.Sigma_e*B',options_.lyapunov_fixed_point_tol,options_.qz_criterium,options_.lyapunov_complex_threshold, [], options_.debug);
 
 if size(u,2) > 0
-    i_stat = find(any(abs(ghx*u) < options_.schur_vec_tol,2)); %only set those variances of objective function for which variance is finite
+    i_stat = find(all(abs(ghx*u) < options_.schur_vec_tol,2)); %only set those variances of objective function for which variance is finite
     ghx = ghx(i_stat,:);
     ghu = ghu(i_stat,:);
 else
```

With the patch:

```
== ROOTS=1
objective at the end: 100000000.100000, g = 1.5000
theoretical variance of r1 in stoch_simul: Inf
== ROOTS=2
objective at the end: 100000000.100000, g = 1.5000
theoretical variance of r1 in stoch_simul: NaN
```

## A second fault of `osr`: a start without solution is not reported
`matlab/+osr/run.m`, line 136, tests `if info~=0` where `info` is the vector returned by `osr.objective` (four elements when the solution fails, the third of them 0). The condition is true only if all elements are nonzero, so nothing is said and the search starts from the penalty. This is entry #90 of pydynare's bug list (github.com/harry-jackson/pydynare); it is confirmed here with MATLAB: `dynare osr_unit_roots -DG0=0.5 -DWALK=0` (indeterminacy at the start) prints "Initial value of the objective function: 1e+08" and no reason.

```
== G0=0.5 WALK=0, installed
OSR: Initial value of the objective function: 1e+08
Objective function :            1e+08
ERROR: Blanchard & Kahn conditions are not satisfied: indeterminacy.
```

```diff
--- a/matlab/+osr/run.m	2026-12-28 00:52:45
+++ b/matlab/+osr/run.m	2026-12-28 00:52:45
@@ -133,7 +133,7 @@
     %% do initial checks
     [loss,info]=osr.objective(par_0,M_,oo_,options_,i_params,inv_order_var(i_var),W(i_var,i_var));
 end
-if info~=0
+if info(1)~=0
     print_info(info, options_.noprint, options_);
 else
     if ~options_.noprint
```

With this second patch, `print_info` is reached, and as it raises an error, `osr` stops at the start with the reason:

```
== G0=0.5 WALK=0, patched
ERROR: Blanchard & Kahn conditions are not satisfied: indeterminacy.
```

That is a change of behaviour: today the search can leave such a region.
