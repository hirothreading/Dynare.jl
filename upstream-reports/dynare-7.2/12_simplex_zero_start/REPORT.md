# Simplex optimizer (`mode_compute=8`, `opt_algo=8`): endless loop when an element of the start is zero and its first step has no solution

## Summary
`simplex_initialization` shrinks the wrong step length in that case, evaluates the same point for ever and never returns. It can happen with an objective that returns a failure flag, as in estimation, when the initial value of a parameter is zero.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
```matlab
% The simplex (mode_compute = 8, opt_algo = 8) with a start that has a zero element whose first step has no solution.
% The objective has no solution (exit flag 0) for x(1) > 0.0001. The script stops it after 2000 evaluations.
% Run: addpath <dynare>/matlab; dynare_config; simplex_loop
global EVALS POINTS
EVALS = 0; POINTS = [];
options_ = default_option_values(struct('dname', 'loop', 'fname', 'loop', 'bytecode', false, 'block', false));
try
    x = dynare_minimize_objective(@simplex_objective, [0; 1], 8, options_, [], {'a'; 'b'}, [], []);
    fprintf('CHECK the search ended: x = %g %g\n', x);
catch e
    fprintf('CHECK stopped: %s\n', e.message);
end
fprintf('CHECK evaluations: %d, distinct points: %d\n', EVALS, size(unique(POINTS, 'rows'), 1));
disp_points = unique(POINTS, 'rows');
for k = 1:size(disp_points, 1), fprintf('CHECK   x = %.6g %.6g\n', disp_points(k, :)); end
```

```matlab
function [f, info, exit_flag] = simplex_objective(x)
global EVALS POINTS
EVALS = EVALS + 1;
POINTS(end+1, :) = x(:)';
if EVALS > 2000, error('more than 2000 evaluations'); end
info = 0;
exit_flag = x(1) <= 1e-4;     % no solution for x(1) > 0.0001 (the first step from 0 is 0.00025)
f = sum((x(:) + 1).^2);
if ~exit_flag, f = 1e8; end
end
```

Output (the prefix `CHECK` of each line is left out):

```
== simplex_loop
stopped: more than 2000 evaluations
evaluations: 2001, distinct points: 2
  x = 0 1
  x = 0.00025 1
```

## Analysis
`matlab/optimization/simplex_optimization_routine.m`, lines 566-578 (`simplex_initialization`):

```matlab
        while ~nopenalty_flag
            if y(j)~=0
                delta(j) = delta(j)/1.1;
            else
                zero_delta = zero_delta/1.1;
            end
```

`y` is the point that has just been tried: for a zero element of the start, `y(j) = zero_delta`, which is not zero. So `delta(j)`, which is not used for this element, is shrunk and `zero_delta` never is. The test must be on `point(j)`.

## Proposed fix
```diff
--- a/matlab/optimization/simplex_optimization_routine.m	2026-12-28 00:48:10
+++ b/matlab/optimization/simplex_optimization_routine.m	2026-12-28 00:48:10
@@ -564,7 +564,7 @@
     fc_init = fc_init + 1;
     if check_delta
         while ~nopenalty_flag
-            if y(j)~=0
+            if point(j)~=0
                 delta(j) = delta(j)/1.1;
             else
                 zero_delta = zero_delta/1.1;
```

With the patch:

```
== simplex_loop
the search ended: x = -1.00002 -0.999974
evaluations: 561, distinct points: 551
```

If no step of any size has a solution, the loop still does not end (for a zero element or any other); a limit on the number of shrinkings would be a further change.
