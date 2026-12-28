# `evaluate_planner_objective` takes the wrong deterministic shock as the shock of period 1 after a shock declared over several periods

## Summary
With deterministic shocks (`periods`/`values`) beside a stochastic simulation, the conditional welfare uses the shocks of period 1. If an earlier entry of the `shocks` block covers several periods, another shock is used instead, without any message, or Dynare stops with "Index exceeds the number of array elements".

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare shock_periods -DCASE=1` (to 4). Cases 1 and 2 declare the same shocks, and so do cases 3 and 4: once with a range of periods (1 and 3), once period by period (2 and 4).

```
// Conditional welfare with deterministic shocks beside the stochastic ones. The shock of period 1 is u = -0.05 in
// CASE 1 and 2, and e = 0.03, u = -0.05 in CASE 3 and 4. The odd and even cases declare the same shocks, once with a
// range of periods and once period by period.
@#ifndef CASE
@#define CASE=1
@#endif
var y x;
varexo e u;
model;
y = 0.5*y(-1) + x + e + u;
end;
initval;
y = 0;
x = 0;
end;
shocks;
var e; stderr 0.05;
var u; stderr 0.08;
@#if CASE == 1
var e; periods 2:3; values 0.9;
var u; periods 1, 5; values -0.05, 0.4;
@#endif
@#if CASE == 2
var e; periods 2, 3; values 0.9, 0.9;
var u; periods 1, 5; values -0.05, 0.4;
@#endif
@#if CASE == 3
var e; periods 1:2; values 0.03;
var u; periods 1; values -0.05;
@#endif
@#if CASE == 4
var e; periods 1, 2; values 0.03, 0.03;
var u; periods 1; values -0.05;
@#endif
end;
planner_objective -(y^2 + x^2);
ramsey_model(planner_discount=0.95);
steady;
stoch_simul(order=2, irf=0, nograph, noprint);
evaluate_planner_objective;

verbatim;
fprintf('CHECK CASE @{CASE}: conditional welfare (multipliers at steady state) = %.10f\n', oo_.planner_objective_value.conditional.steady_initial_multiplier);
end;
```

Output (the prefix `CHECK` of each line is left out):

```
== CASE=1
CASE 1: conditional welfare (multipliers at steady state) = -0.1742859534
== CASE=2
CASE 2: conditional welfare (multipliers at steady state) = -0.0908765409
== CASE=3
ERROR: Index exceeds the number of array elements. Index must not exceed 2.
in get_initial_state line 429
in evaluate_planner_objective line 304
in driver line 232
== CASE=4
CASE 4: conditional welfare (multipliers at steady state) = -0.0897644154
```

In case 1 the shock `u = 0.4` of period 5 is taken as the shock of period 1.

## Analysis
`matlab/optimal_policy/evaluate_planner_objective.m`, function `get_initial_state`, lines 419-432:

```matlab
    periods=[M_.det_shocks(:).periods];
    ...
    shock_indices=find(periods==1);
    ...
    u([M_.det_shocks(shock_indices).exo_id])=[M_.det_shocks(shock_indices).value];
```

`periods` concatenates the periods of all entries of `M_.det_shocks`, so a position in it is not the number of an entry once one entry has more than one period.

## Proposed fix
```diff
--- a/matlab/optimal_policy/evaluate_planner_objective.m	2026-12-28 00:48:10
+++ b/matlab/optimal_policy/evaluate_planner_objective.m	2026-12-28 00:48:10
@@ -425,7 +425,7 @@
         fprintf(['\nevaluate_planner_objective: Shock values for periods not contained in the initial information set (t=1) have been provided.\n' ...
             'evaluate_planner_objective: Note that they will be ignored.\n'])
     end
-    shock_indices=find(periods==1);
+    shock_indices=find(arrayfun(@(s) any(s.periods==1), M_.det_shocks)); % positions in det_shocks, not in the list of periods
     if any(cellfun(@(x) ~strcmp(x, 'level'), { M_.det_shocks(shock_indices).type }))
         fprintf('\nevaluate_planner_objective: Shock values need to be specified in level.\n')
     end
```

Cases 1 and 3 with the patch give the values of cases 2 and 4:

```
== CASE=1
CASE 1: conditional welfare (multipliers at steady state) = -0.0908765409
== CASE=3
CASE 3: conditional welfare (multipliers at steady state) = -0.0897644154
```
