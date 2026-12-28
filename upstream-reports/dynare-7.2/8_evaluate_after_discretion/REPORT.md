# `evaluate_planner_objective` after `discretionary_policy` stops unless `order=1` is given (nonlinear model)

## Summary
For a model with a nonzero Hessian, `evaluate_planner_objective;` after `discretionary_policy(...)` without `order=1` stops with `Unrecognized field name "ghxx"`. The command itself computes the welfare correctly; only the separate statement fails.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare discretion_welfare` and `dynare discretion_welfare -DORDER=1`:

```
// A nonlinear model (exp) with a quadratic objective, zero steady state. -DORDER=1 adds order=1 to the command.
@#ifndef ORDER
@#define ORDER=0
@#endif
var x pi r;
varexo u;
model;
pi = 0.99*pi(+1) + 0.1*(exp(x)-1) + u;
x = 0.5*x(+1) + 0.4*x(-1) - (r - pi(+1));
end;
shocks;
var u; stderr 0.01;
end;
planner_objective pi^2 + 0.5*x^2 + 0.1*r^2;
@#if ORDER
discretionary_policy(instruments=(r), irf=0, planner_discount=0.99, order=1);
@#else
discretionary_policy(instruments=(r), irf=0, planner_discount=0.99);
@#endif
evaluate_planner_objective;

verbatim;
fprintf('CHECK conditional welfare %.10f, unconditional %.10f\n', oo_.planner_objective_value.conditional, oo_.planner_objective_value.unconditional);
end;
```

Output (the prefix `CHECK` of each line is left out):

```
== dynare discretion_welfare
ERROR: Unrecognized field name "ghxx".
in evaluate_planner_objective line 155
in driver line 160
in dynare line 300
== dynare discretion_welfare -DORDER=1
conditional welfare 0.0097178642, unconditional 0.0098160651
```

## Analysis
`discretionary_policy.m` sets `options_.order = 1` for its own work (lines 34-35) and restores the order of the file at the end (line 53; the default is 2). The rules in `oo_.dr` remain first order. In the following `evaluate_planner_objective`, the test of line 148 of `matlab/optimal_policy/evaluate_planner_objective.m`,

```matlab
    elseif options_.order == 2 && ~M_.hessian_eq_zero %full second order approximation
```

comes before the branch for discretion (line 245) and reads `dr.ghxx`. Excluding discretion from line 148 is not enough: `disp_th_moments`, called in the branch for discretion, also reads `options_.order`.

## Proposed fix
```diff
--- a/matlab/optimal_policy/evaluate_planner_objective.m	2026-12-28 00:48:53
+++ b/matlab/optimal_policy/evaluate_planner_objective.m	2026-12-28 00:48:53
@@ -77,6 +77,9 @@
 % along with Dynare.  If not, see <https://www.gnu.org/licenses/>.
 
 dr = oo_.dr;
+if options_.discretionary_policy
+    options_.order = 1; % the solution is linear; discretionary_policy.m has restored the order of the file
+end
 if isempty(options_.qz_criterium)
     options_.qz_criterium = 1+1e-6;
 end
```

With the patch, without `order=1` (the same values as with it):

```
== dynare discretion_welfare
conditional welfare 0.0097178642, unconditional 0.0098160651
```
