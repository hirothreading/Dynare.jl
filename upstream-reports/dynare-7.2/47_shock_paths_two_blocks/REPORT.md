# `shock_paths`: two blocks learnt in the same period stop the setup if one has an integer and the other a date

## Summary
`perfect_foresight_with_expectation_errors_setup` stops with `Too many input arguments.` when `learnt_in` of one `shock_paths` block is an integer and that of another is a date, and both mean the same period.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare two_blocks` (3 and 2002Y, with `first_simulation_period=2000Y`) and `dynare two_blocks -DCASE=2` (3 and 3):

```
// Two shock_paths blocks learnt in the same period, one with an integer for learnt_in and one with a date.
//   CASE=1: learnt_in=3 and learnt_in=2002Y;  CASE=2: learnt_in=3 for both.
@#ifndef CASE
@#define CASE = 1
@#endif
var y;
varexo x g;
model;
y = 0.5*y(-1) + 0.2*y(+1) + x + g;
end;
initval;
y = 0; x = 0; g = 0;
end;
steady;
shock_paths(learnt_in=3);
var x; periods 4; values 0.1;
end;
@#if CASE == 1
shock_paths(learnt_in=2002Y);
@#else
shock_paths(learnt_in=3);
@#endif
var g; periods 5; values 0.2;
end;
perfect_foresight_with_expectation_errors_setup(periods=10, first_simulation_period=2000Y);
perfect_foresight_with_expectation_errors_solver;
verbatim;
fprintf('CHECK CASE @{CASE}: status %d; x in period 4: %g; g in period 5: %g\n', oo_.deterministic_simulation.status, oo_.exo_simul(5, 1), oo_.exo_simul(6, 2));
end;
```

Output (the prefix `CHECK` of each line is left out):

```
== two_blocks
ERROR: Too many input arguments.
  in perfect_foresight_with_expectation_errors_setup line 192
  in driver line 181
  in dynare line 300
== two_blocks -DCASE=2
CASE 2: status 1; x in period 4: 0.1; g in period 5: 0.2
```

## Analysis
`matlab/perfect-foresight-models/perfect_foresight_with_expectation_errors_setup.m`, lines 187-191:

```matlab
            block_idx = find(cellfun(@(x) (isa(x, 'numeric') && x == info_period), ...));
            if ~isempty(first_simulation_period)
                block_idx = [block_idx; find(cellfun(@(x) (isa(x, 'dates') && x == ...), ...))];
            end
            for i = block_idx
```

Both `find` return rows. With `;` two blocks give a column, and `for` runs over columns: `i` is the vector of both numbers.

## Proposed fix
```diff
--- a/matlab/perfect-foresight-models/perfect_foresight_with_expectation_errors_setup.m
+++ b/matlab/perfect-foresight-models/perfect_foresight_with_expectation_errors_setup.m
@@ -186,7 +186,7 @@
 
             block_idx = find(cellfun(@(x) (isa(x, 'numeric') && x == info_period), {M_.shock_paths.learnt_in}));
             if ~isempty(first_simulation_period)
-                block_idx = [block_idx; find(cellfun(@(x) (isa(x, 'dates') && x == first_simulation_period + info_period - 1), {M_.shock_paths.learnt_in}))];
+                block_idx = [block_idx, find(cellfun(@(x) (isa(x, 'dates') && x == first_simulation_period + info_period - 1), {M_.shock_paths.learnt_in}))];
             end
             for i = block_idx
                 for p = info_period:(periods + M_.shock_paths(i).contains_endval)
```

With the patch:

```
== two_blocks
CASE 1: status 1; x in period 4: 0.1; g in period 5: 0.2
```
