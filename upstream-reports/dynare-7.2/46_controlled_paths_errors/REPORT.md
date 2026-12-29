# `perfect_foresight_controlled_paths`: five valid inputs that stop with an indexing error or a message about another variable

## Summary
The solver stops with an unrelated error for: a linear model with a path in the last period; a single simulation period (also the last informational period with expectation errors); a shock in period 0; a tolerance `tolf` below the residual already reached; and `homotopy_exclude_varexo` with the variable left free, where the intended message is not reached or names another variable. `stack_solve_algo=1` solves the first, the second and the fourth.

Three of them are in the bug list of pydynare, a Python port of Dynare (`DYNARE_BUGS.md` in github.com/harry-jackson/pydynare, entries 161, 967 and 160), found there under Octave and confirmed here with MATLAB.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare controlled_paths -DCASE=0` to `-DCASE=6`, and `-DALGO=1` for `stack_solve_algo=1`:

```
// perfect_foresight_controlled_paths where the solver stops with an unrelated error.
//   CASE=1: linear model, a path in the last period;  CASE=2: one simulation period;  CASE=3: a shock in period 0 (the initial condition);
//   CASE=4: tolf=1e-10;  CASE=5: homotopy_exclude_varexo with the free variable in the second place;  CASE=6: the same in the first place;  CASE=0: runs.
// ALGO: stack_solve_algo.
@#ifndef CASE
@#define CASE = 0
@#endif
@#ifndef ALGO
@#define ALGO = 0
@#endif
var y pie r a;
varexo e_a e_u e_r;
parameters beta kappa sigma phi rho pistar rbar;
beta = 0.99; kappa = 0.1; sigma = 1; phi = 1.5; rho = 0.9; pistar = 0.5; rbar = 1;
@#if CASE == 1
model(linear);
@#else
model;
@#endif
y = y(+1) - (r - rbar - pie(+1))/sigma + a;
pie - pistar = beta*(pie(+1) - pistar) + kappa*y + e_u;
r = rbar + pistar + phi*(pie - pistar) + e_r;
@#if CASE == 4
a = rho*a(-1) + e_a - 0.1*a^3;
@#else
a = rho*a(-1) + e_a;
@#endif
end;
initval;
y = 0; pie = pistar; r = rbar + pistar; a = 0;
end;
steady;
@#define P = 20
@#if CASE == 2
@#define P = 1
@#endif
perfect_foresight_controlled_paths;
@#if CASE == 1
exogenize r; periods 20; values 1.2; endogenize e_r;
@#elseif CASE == 2
exogenize r; periods 1; values 1.2; endogenize e_r;
@#else
exogenize r; periods 2:4; values 1.2; endogenize e_r;
@#endif
end;
shocks;
@#if CASE == 3
var e_a; periods 0:1; values 0.1;
@#else
var e_a; periods 1; values 0.1;
@#endif
end;
perfect_foresight_setup(periods=@{P});
@#if CASE == 4
perfect_foresight_solver(tolf=1e-10, stack_solve_algo=@{ALGO});
@#elseif CASE == 5
perfect_foresight_solver(homotopy_exclude_varexo=(e_a, e_r));
@#elseif CASE == 6
perfect_foresight_solver(homotopy_exclude_varexo=(e_r));
@#else
perfect_foresight_solver(stack_solve_algo=@{ALGO});
@#endif
verbatim;
fprintf('CHECK CASE @{CASE}, stack_solve_algo=@{ALGO}: status %d, largest residual %.1e\n', oo_.deterministic_simulation.status, oo_.deterministic_simulation.error);
end;
```

Output (the prefix `CHECK` of each line is left out):

```
== controlled_paths -DCASE=0
CASE 0, stack_solve_algo=0: status 1, largest residual 4.4e-16
== controlled_paths -DCASE=1
ERROR: Index in position 1 exceeds array bounds. Index must not exceed 20.
  in controlled_paths_substitute_stacked_jacobian line 36
  in sim1_linear line 145
  in perfect_foresight_solver_core line 177
== controlled_paths -DCASE=2
ERROR: Index exceeds the number of array elements. Index must not exceed 4.
  in controlled_paths_substitute_stacked_jacobian line 30
  in sim1 line 105
  in perfect_foresight_solver_core line 179
== controlled_paths -DCASE=3
ERROR: Array indices must be positive integers or logical values.
  in controlled_paths_by_period line 89
  in perfect_foresight_setup line 82
  in driver line 279
== controlled_paths -DCASE=4
ERROR: Index exceeds the number of array elements. Index must not exceed 1.
  in sim1 line 182
  in perfect_foresight_solver_core line 179
  in homotopy_loop line 405
== controlled_paths -DCASE=5
ERROR: Array indices must be positive integers or logical values.
  in perfect_foresight_solver line 111
  in driver line 281
  in dynare line 300
== controlled_paths -DCASE=6
ERROR: Exogenous e_a cannot be in the homotopy_exclude_varexo option and a perfect_foresight_controlled_paths or shock_paths+exogenize block at the same time
  in perfect_foresight_solver line 111
  in driver line 281
  in dynare line 300
== controlled_paths -DCASE=1 -DALGO=1
CASE 1, stack_solve_algo=1: status 1, largest residual 2.2e-16
== controlled_paths -DCASE=2 -DALGO=1
CASE 2, stack_solve_algo=1: status 1, largest residual 2.2e-16
== controlled_paths -DCASE=4 -DALGO=1
CASE 4, stack_solve_algo=1: status 1, largest residual 6.7e-16
```

## Analysis
In `matlab/perfect-foresight-models/`:

- **Case 1**: `sim1_linear.m`, line 145, passes `repmat(steadystate_x', periods, 1)`; `controlled_paths_substitute_stacked_jacobian.m` reads row `p+M_.maximum_lag`.
- **Case 2**: `controlled_paths_substitute_stacked_jacobian.m`, line 30: for `p == 1` it takes `y(1:2*M_.endo_nbr)`, two periods.
- **Case 3**: `controlled_paths_by_period.m`, lines 87-91: the check against the `shocks` block uses the period of the shock as an index.
- **Case 4**: `lin_solve.m`, lines 40-43: `if norm(b) < sqrt(eps)` it returns the scalar `x = 0`, and `sim1.m`, line 182, takes elements of it.
- **Cases 5 and 6**: `perfect_foresight_solver.m`, lines 109-111: `excluded_exo_ids` are positions in `M_.exo_names(exo_ids)` but are used in `M_.exo_names`, and only the first one, which is 0 if that name is not concerned.

## Proposed fix
```diff
--- a/matlab/perfect-foresight-models/lin_solve.m
+++ b/matlab/perfect-foresight-models/lin_solve.m
@@ -38,7 +38,7 @@
 end
 
 if norm(b) < sqrt(eps) % then x = 0 is a solution
-    x = 0;
+    x = zeros(size(b));
     return
 end
 
--- a/matlab/perfect-foresight-models/sim1_linear.m
+++ b/matlab/perfect-foresight-models/sim1_linear.m
@@ -142,7 +142,7 @@
 [res, A] = linear_perfect_foresight_problem(Y, jacobian, y0, yT, exogenousvariables, params, steadystate_y, maximum_lag, periods, ny);
 
 if ~isempty(controlled_paths_by_period)
-    A = controlled_paths_substitute_stacked_jacobian(A, repmat(steadystate_y, periods, 1), steadystate_y, steadystate_y, repmat(steadystate_x', periods, 1), steadystate_y, controlled_paths_by_period, M_);
+    A = controlled_paths_substitute_stacked_jacobian(A, repmat(steadystate_y, periods, 1), steadystate_y, steadystate_y, repmat(steadystate_x', maximum_lag+periods+M_.maximum_lead, 1), steadystate_y, controlled_paths_by_period, M_);
 end
 
 % Evaluation of the maximum residual at the initial guess (steady state for the endogenous variables).
--- a/matlab/perfect-foresight-models/controlled_paths_substitute_stacked_jacobian.m
+++ b/matlab/perfect-foresight-models/controlled_paths_substitute_stacked_jacobian.m
@@ -26,7 +26,9 @@
 for p = 1:periods
     nsubst = length(controlled_paths_by_period(p).exogenize_id);
     if nsubst > 0
-        if p == 1
+        if p == 1 && periods == 1
+            y3n = [ y0; y; yT ];
+        elseif p == 1
             y3n = [ y0; y(1:2*M_.endo_nbr) ];
         elseif p == periods
             y3n = [ y(end-2*M_.endo_nbr+1:end); yT ];
--- a/matlab/perfect-foresight-models/controlled_paths_by_period.m
+++ b/matlab/perfect-foresight-models/controlled_paths_by_period.m
@@ -84,7 +84,7 @@
         if isa(prange, 'dates')
             prange = transpose(prange - first_simulation_period + 1);
         end
-        for p = prange
+        for p = prange(prange >= 1) % period 0 and before: the initial condition
             exo_id = M_.det_shocks(i).exo_id;
             if ismember(exo_id, controlled_paths_by_period(p).endogenize_id)
                 error('Exogenous variable %s is present in both the shocks and the perfect_foresight_controlled_paths in period %d', M_.exo_names{exo_id}, p);
--- a/matlab/perfect-foresight-models/perfect_foresight_solver.m
+++ b/matlab/perfect-foresight-models/perfect_foresight_solver.m
@@ -106,9 +106,9 @@
         end
         exo_ids = oo_.deterministic_simulation.controlled_paths_by_period(p).endogenize_id;
         if ~isempty(options_.simul.homotopy_exclude_varexo)
-            [is_excluded, excluded_exo_ids] = ismember(options_.simul.homotopy_exclude_varexo, M_.exo_names(exo_ids));
+            is_excluded = ismember(M_.exo_names(exo_ids), options_.simul.homotopy_exclude_varexo);
             if any(is_excluded)
-                error('Exogenous %s cannot be in the homotopy_exclude_varexo option and a perfect_foresight_controlled_paths or shock_paths+exogenize block at the same time', M_.exo_names{excluded_exo_ids(1)})
+                error('Exogenous %s cannot be in the homotopy_exclude_varexo option and a perfect_foresight_controlled_paths or shock_paths+exogenize block at the same time', M_.exo_names{exo_ids(find(is_excluded, 1))})
             end
         end
     end
```

With the patch:

```
== controlled_paths -DCASE=1
CASE 1, stack_solve_algo=0: status 1, largest residual 6.9e-17
== controlled_paths -DCASE=2
CASE 2, stack_solve_algo=0: status 1, largest residual 2.8e-17
== controlled_paths -DCASE=3
CASE 3, stack_solve_algo=0: status 1, largest residual 4.4e-16
== controlled_paths -DCASE=4
CASE 4, stack_solve_algo=0: status 1, largest residual 1.9e-12
== controlled_paths -DCASE=5
ERROR: Exogenous e_r cannot be in the homotopy_exclude_varexo option and a perfect_foresight_controlled_paths or shock_paths+exogenize block at the same time
  in perfect_foresight_solver line 111
  in driver line 281
  in dynare line 300
== controlled_paths -DCASE=6
ERROR: Exogenous e_r cannot be in the homotopy_exclude_varexo option and a perfect_foresight_controlled_paths or shock_paths+exogenize block at the same time
  in perfect_foresight_solver line 111
  in driver line 281
  in dynare line 300
```
