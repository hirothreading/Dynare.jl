# `NumgradAlgorithm=15` (`numgrad5_.m`): the gradient is wrong from the second parameter on

## Summary
The five-point formula of `numgrad5_.m` leaves each parameter at `x - 2h` after computing its derivative, so the derivatives of the later parameters are taken at another point. The error is of the order of the step.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
```matlab
% The numerical gradients that csminwel uses (key NumgradAlgorithm of optim), on a function whose gradient is known.
% Run: addpath <dynare>/matlab; dynare_config; gradient_quadratic
f = @quadratic;
x = [1; 2; 3];
exact = [x(2)+x(3); x(1)+x(3); x(1)+x(2)];
h = 1e-2;
fprintf('CHECK exact gradient                    : %.6f %.6f %.6f\n', exact);
f0 = f(x);
fprintf('CHECK NumgradAlgorithm  2 (numgrad2.m)  : %.6f %.6f %.6f\n', numgrad2(f, f0, x, 1e8, h));
fprintf('CHECK NumgradAlgorithm  3 (numgrad3.m)  : %.6f %.6f %.6f\n', numgrad3(f, f0, x, 1e8, h));
fprintf('CHECK NumgradAlgorithm  5 (numgrad5.m)  : %.6f %.6f %.6f\n', numgrad5(f, f0, x, 1e8, h));
fprintf('CHECK NumgradAlgorithm 13 (numgrad3_.m) : %.6f %.6f %.6f\n', numgrad3_(f, f0, x, 1e8, h));
fprintf('CHECK NumgradAlgorithm 15 (numgrad5_.m) : %.6f %.6f %.6f\n', numgrad5_(f, f0, x, 1e8, h));
```

```matlab
function [value, info, exit_flag, unused, unused2] = quadratic(x)
% A function whose gradient is known, with the first five outputs of dsge_likelihood.
value = x(1)*x(2) + x(2)*x(3) + x(1)*x(3);
info = 0;
exit_flag = 1;
unused = [];
unused2 = [];
end
```

Output (the prefix `CHECK` of each line is left out):

```
== gradient_quadratic
exact gradient                    : 5.000000 4.000000 3.000000
NumgradAlgorithm  2 (numgrad2.m)  : 5.000000 4.000000 3.000000
NumgradAlgorithm  3 (numgrad3.m)  : 5.000000 4.000000 3.000000
NumgradAlgorithm  5 (numgrad5.m)  : 5.000000 4.000000 3.000000
NumgradAlgorithm 13 (numgrad3_.m) : 5.000000 4.000000 3.000000
NumgradAlgorithm 15 (numgrad5_.m) : 5.000000 3.980000 2.960000
```

## Analysis
`matlab/optimization/numgrad5_.m`, lines 47-71: the loop changes `x(i)` four times and ends without `x(i) = xiold;`, which `numgrad3_.m` has on line 72. The gradient at `[1 2 3]` is taken at `[1 2 3]`, `[0.98 2 3]` and `[0.98 1.96 3]`.

## Proposed fix
```diff
--- a/matlab/optimization/numgrad5_.m
+++ b/matlab/optimization/numgrad5_.m
@@ -68,4 +68,5 @@
         g(i) = 0;
         badg = 1;
     end
+    x(i) = xiold;
 end
```

With the patch:

```
== gradient_quadratic
exact gradient                    : 5.000000 4.000000 3.000000
NumgradAlgorithm  2 (numgrad2.m)  : 5.000000 4.000000 3.000000
NumgradAlgorithm  3 (numgrad3.m)  : 5.000000 4.000000 3.000000
NumgradAlgorithm  5 (numgrad5.m)  : 5.000000 4.000000 3.000000
NumgradAlgorithm 13 (numgrad3_.m) : 5.000000 4.000000 3.000000
NumgradAlgorithm 15 (numgrad5_.m) : 5.000000 4.000000 3.000000
```
