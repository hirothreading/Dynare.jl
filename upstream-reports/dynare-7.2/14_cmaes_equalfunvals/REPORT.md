# CMA-ES (`cmaes.m`): `equalfunvals` stops the search at the first generation with equal best values

## Summary
The test "equal function values in more than a third of the last generations" is true at the first occurrence during the first `3*(10+N)` generations, because the record of generations starts with zeros. With `osr` or `estimation`, where all points without solution get the same value, a search started in or near such a region can end at once.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
```matlab
% CMA-ES next to a region "without solution" (x < 1), where the objective returns the same large value, as
% osr.objective does. The start, x = 1.2, has a solution; the minimum is at x = 2.
% Run: addpath <dynare>/matlab; dynare_config; equalfunvals_start
options_ = default_option_values(struct('dname', 'e', 'fname', 'e', 'bytecode', false, 'block', false));
options_.silent_optimizer = true;
for seed = [34 41 47 53]
    rng(seed, 'twister');
    [x, f, ~, ~, ~, ~, info] = dynare_minimize_objective(@flat_objective, 1.2, 9, options_, [-5 3], {'x'}, [], []);
    fprintf('CHECK seed %d: x = %8.5f, f = %-11.5g generations %3d, stop: %s\n', seed, x, f, info.iterations, info.message);
end
```

```matlab
function f = flat_objective(x)
if x < 1
    f = 1e8;
else
    f = (x - 2)^2;
end
end
```

Output (the prefix `CHECK` of each line is left out):

```
== equalfunvals_start
seed 34: x =  2.29793, f = 0.088764    generations   2, stop: equalfunvals
seed 41: x =  1.20000, f = 0.64        generations   1, stop: equalfunvals
seed 47: x =  1.20000, f = 0.64        generations   1, stop: equalfunvals
seed 53: x =  1.20000, f = 0.64        generations   1, stop: equalfunvals
```

In these four runs the search ends after one or two generations, three of them at the start itself, although the start has a solution and the minimum is next to it. The four seeds were picked among seeds 1 to 100, where 8 end early in this way; with most seeds the search succeeds.

## Analysis
`matlab/optimization/cmaes.m`, line 430:

```matlab
    arrEqualFunvals = zeros(1,10+N);
```

and lines 1427-1430:

```matlab
                arrEqualFunvals = [countiter arrEqualFunvals(1:end-1)];
                % stop if this happens in more than 33%
                if arrEqualFunvals(end) > countiter - 3 * length(arrEqualFunvals)
                    stopflag(end+1) = {'equalfunvals'};
```

While fewer than `10+N` generations with equal values have been recorded, `arrEqualFunvals(end)` is 0, and `0 > countiter - 3*(10+N)` holds as long as `countiter < 3*(10+N)`.

## Proposed fix
```diff
--- a/matlab/optimization/cmaes.m	2026-12-28 01:05:05
+++ b/matlab/optimization/cmaes.m	2026-12-28 01:05:05
@@ -427,7 +427,7 @@
     flgWarnOnEqualFunctionValues = myevalbool(opts.WarnOnEqualFunctionValues);
     flgEvalParallel = myevalbool(opts.EvalParallel);
     stopOnEqualFunctionValues = myeval(opts.StopOnEqualFunctionValues);
-    arrEqualFunvals = zeros(1,10+N);
+    arrEqualFunvals = -inf(1,10+N); % no generation recorded yet
     flgDiagonalOnly = myeval(opts.DiagonalOnly);
     flgActiveCMA = myeval(opts.CMA.active);
     noiseHandling = myevalbool(opts.Noise.on);
```

With the patch:

```
== equalfunvals_start
seed 34: x =  2.00000, f = 1.3198e-14  generations  42, stop: tolfun
seed 41: x =  2.00000, f = 5.128e-13   generations  54, stop: tolfun
seed 47: x =  2.00000, f = 2.4603e-15  generations  45, stop: tolfun
seed 53: x =  2.00000, f = 2.2109e-12  generations  45, stop: tolfun
```
