# Perfect foresight with a linear model: a system without solution is reported as solved

## Summary
With `model(linear)` (or `linear_approximation`), when the stacked system is singular and has no solution, `perfect_foresight_solver` ends with `status = 1` and a path that does not satisfy the model. Only MATLAB's warning about a singular matrix says that something is wrong.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare singular`:

```
// A linear model with a controlled path that no solution can give: the shock x, left free in exchange, has no effect on the variable a.
var y a;
varexo e x;
model(linear);
y = 0.5*y(-1) + 0.2*y(+1) + x;
a = 0.9*a(-1) + e;
end;
perfect_foresight_controlled_paths;
exogenize a; periods 3; values 0.5; endogenize x;
end;
perfect_foresight_setup(periods=20);
perfect_foresight_solver;
verbatim;
s = oo_.deterministic_simulation;
fprintf('CHECK status = %d, largest residual reported = %.3g\n', s.status, s.error);
fprintf('CHECK a in periods 1 to 5: %.4f %.4f %.4f %.4f %.4f; e is zero in all periods: %d\n', oo_.endo_simul(2, 2:6), all(oo_.exo_simul(:, 1) == 0));
end;
```

Output (the prefix `CHECK` of each line is left out):

```
== singular
status = 1, largest residual reported = 0.556
a in periods 1 to 5: 0.0000 0.5556 0.5000 0.4500 0.4050; e is zero in all periods: 1
```

## Analysis
`matlab/perfect-foresight-models/sim1_linear.m`. Lines 162-176 count on an exception for a singular system:

```matlab
try
    dY = -lin_solve(A, res, options_);
    ...
catch
    % Normally, because the model is linear, the solution of the perfect foresight model should
    % be obtained in one Newton step. This is not the case if the model is singular.
    success = false;
```

`A\b` does not raise one: MATLAB warns and returns numbers. The residual is computed (line 199) but lines 206-219 test it for `NaN`, `Inf` and complex numbers only, not for its size.

## Proposed fix
Compare the residual with the tolerance of the solver (`tolf`):

```diff
--- a/matlab/perfect-foresight-models/sim1_linear.m
+++ b/matlab/perfect-foresight-models/sim1_linear.m
@@ -203,12 +203,14 @@
     printline(80);
 end
 
-if any(isnan(res)) || any(isinf(res)) || any(isnan(Y)) || any(isinf(Y)) || ~isreal(res) || ~isreal(Y)
-    success = false; % NaN or Inf occurred
+if any(isnan(res)) || any(isinf(res)) || any(isnan(Y)) || any(isinf(Y)) || ~isreal(res) || ~isreal(Y) || ERR > options_.dynatol.f
+    success = false; % NaN or Inf occurred, or the system has no solution
     if verbose
         skipline()
         if ~isreal(res) || ~isreal(Y)
             disp('Simulation terminated with imaginary parts in the residuals or endogenous variables.')
+        elseif isfinite(ERR)
+            disp('The solution of the linear system does not satisfy the model: the system is singular.')
         else
             disp('Simulation terminated with NaN or Inf in the residuals or endogenous variables.')
         end
```

With the patch:

```
== singular
status = 0, largest residual reported = 0.00109
a in periods 1 to 5: 0.0000 0.0000 0.0000 0.0000 0.0000; e is zero in all periods: 1
```
