# `ramsey_constraints`: the complementarity condition has the right sign only if the planner's objective is a loss

## Summary
The manual describes the planner's problem as a maximization (`ramsey_model`: "maximizing the policy maker objective function"). With an objective written that way (a utility) and `ramsey_constraints`, perfect foresight either fails, or, with two bounds, reports success with the wrong bound binding. Written as a loss (the same problem for the first order conditions) the results are right.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare bound_sign`, with `-DUTILITY=1` for the utility and `-DTWO=1` for two bounds. The first order conditions of the two forms differ only in the signs of the multipliers, so the paths of `x`, `pai` and `r` should be the same.

```
// Lower bound on the policy rate under commitment. The objective is a loss by default and the same function with the
// opposite sign, a utility to maximize, with -DUTILITY=1: the two declare the same problem. -DTWO=1 adds an upper bound.
@#ifndef UTILITY
@#define UTILITY=0
@#endif
@#ifndef TWO
@#define TWO=0
@#endif
var pai x r d;
varexo v;
model;
pai = 0.99*pai(+1) + 0.1*x;
x = x(+1) - (r - pai(+1)) + d;
d = 0.8*d(-1) + v;
end;
@#if UTILITY
planner_objective -(pai^2 + 0.5*x^2 + 0.1*r^2);
@#else
planner_objective pai^2 + 0.5*x^2 + 0.1*r^2;
@#endif
ramsey_model(planner_discount=0.99);
ramsey_constraints;
@#if TWO
-0.01 < r < 0.002;
@#else
r > -0.01;
@#endif
end;
steady;
shocks;
var v;
periods 1:4;
values -0.02;
end;
perfect_foresight_setup(periods=40);
perfect_foresight_solver(lmmcp);

verbatim;
fprintf('CHECK status = %d\n', oo_.deterministic_simulation.status);
fprintf('CHECK r, periods 1 to 8:'); fprintf(' %8.4f', oo_.endo_simul(strcmp('r', M_.endo_names), 2:9)); fprintf('\n');
end;
```

Output (the prefix `CHECK` of each line is left out; `TWO=0, UTILITY=0` etc. name the runs):

```
== TWO=0, UTILITY=0
status = 1
r, periods 1 to 8:  -0.0100  -0.0100  -0.0100  -0.0100  -0.0100  -0.0100  -0.0100  -0.0100
== TWO=0, UTILITY=1
status = 0
r, periods 1 to 8:  -0.0033  -0.0062  -0.0085  -0.0099  -0.0084  -0.0067  -0.0053  -0.0042
== TWO=1, UTILITY=0
status = 1
r, periods 1 to 8:  -0.0100  -0.0100  -0.0100  -0.0100  -0.0100  -0.0100  -0.0100  -0.0100
== TWO=1, UTILITY=1
status = 1
r, periods 1 to 8:   0.0020   0.0020   0.0020   0.0020   0.0020   0.0020   0.0020   0.0020
```

With the utility and one bound, the simulation fails (`status = 0`; the path printed is what the homotopy left). With the utility and two bounds it succeeds, and the rate sits at its **upper** bound after a shock that should push it to the lower one.

## Analysis
The preprocessor writes each line of `ramsey_constraints` as a complementarity condition on the planner's first order condition of that variable, and the solver (here `lmmcp`) requires that condition to be nonnegative at a lower bound and nonpositive at an upper bound. That is the condition of a minimum. For a maximization the first order condition has the opposite sign (with the multipliers changing sign with it).

## Suggested fix
Not tested, and not in the MATLAB code: either the preprocessor negates the conditions written into the complementarity problem, or the manual says that with `ramsey_constraints` the objective must be a loss to be minimized. Note that the first would change the results of files that are right today, such as the test-suite files with a loss. Telling the two cases apart needs the user to say which one is meant.
