# `perfect_foresight_controlled_paths` with a homotopy: the shocks on the other exogenous variables disappear from the result

## Summary
With `homotopy_max_completion_share` below 1 and the default first step, a simulation with controlled paths ends with `status = 1` but without the shocks on the exogenous variables that the controlled paths don't concern. No message.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare homotopy -DCASE=1` (to 3). `e_y` has a shock of 0.3 in period 2, and consumption is controlled in the same period.

```
// perfect_foresight_controlled_paths beside a shock on another variable, with a homotopy that stops at 80% of the shocks.
// CASE=1: default first step (the first step that succeeds is the last one); CASE=2: smaller steps; CASE=3: no homotopy.
@#ifndef CASE
@#define CASE = 1
@#endif
var c k y;
varexo x e_y;
parameters alph gam delt bet aa;
alph = 0.5; gam = 0.5; delt = 0.02; bet = 0.05; aa = 0.5;
model;
c + k - aa*x*k(-1)^alph - (1-delt)*k(-1);
c^(-gam) - (1+bet)^(-1)*(aa*alph*x(+1)*k^(alph-1) + 1 - delt)*c(+1)^(-gam);
y = k(-1)*0.1 + e_y;
end;
initval;
x = 1; e_y = 0;
k = ((delt+bet)/(1.0*aa*alph))^(1/(alph-1));
c = aa*k^alph - delt*k;
y = k*0.1;
end;
steady;
perfect_foresight_controlled_paths;
exogenize c; periods 2; values 1.6; endogenize x;
end;
shocks;
var e_y; periods 2; values 0.3;
end;
perfect_foresight_setup(periods=20);
@#if CASE == 1
perfect_foresight_solver(homotopy_max_completion_share=0.8, homotopy_linearization_fallback);
@#endif
@#if CASE == 2
perfect_foresight_solver(homotopy_max_completion_share=0.8, homotopy_linearization_fallback, homotopy_initial_step_size=0.4);
@#endif
@#if CASE == 3
perfect_foresight_solver;
@#endif
verbatim;
i = strcmp(M_.exo_names, 'e_y'); j = strcmp(M_.endo_names, 'y');
fprintf('CHECK CASE @{CASE}: status %d; e_y in period 2: %.6f; y in period 2: %.6f; c in period 2: %.6f\n', ...
        oo_.deterministic_simulation.status, oo_.exo_simul(3, i), oo_.endo_simul(j, 3), oo_.endo_simul(strcmp(M_.endo_names, 'c'), 3));
end;
```

Output (the prefix `CHECK` of each line is left out):

```
== homotopy
CASE 1: status 1; e_y in period 2: 0.000000; y in period 2: 1.276355; c in period 2: 1.600000
== homotopy -DCASE=2
CASE 2: status 1; e_y in period 2: 0.300000; y in period 2: 1.576355; c in period 2: 1.600000
== homotopy -DCASE=3
CASE 3: status 1; e_y in period 2: 0.300000; y in period 2: 1.576368; c in period 2: 1.600000
```

## Analysis
`matlab/perfect-foresight-models/perfect_foresight_solver.m`, function `homotopy_loop`, lines 390-400. As long as no step has succeeded, and unless it is the first step at the full share, the initial guess of the exogenous variables is reset:

```matlab
                    exo_simul(simperiods,:) = exobase(simperiods,:);
```

The comment above says that this concerns the initial guess for the controlled paths, that is, the variables that these leave free. The line resets all of them, and so removes the shocks that `create_scenario` had just put there. If the step succeeds, the next steps rebuild the scenario from the original shocks and the error disappears (case 2). If it is the last one, as with `homotopy_max_completion_share=0.8` and the default first step, it stays in the result (case 1).

Dynare's tests `homotopy_linearization_condpaths` and `homotopy_marglinearization_condpaths` use the options this way, but check only the periods and variables that are controlled.

## Proposed fix
```diff
--- a/matlab/perfect-foresight-models/perfect_foresight_solver.m
+++ b/matlab/perfect-foresight-models/perfect_foresight_solver.m
@@ -395,7 +395,10 @@
                 if iteration == 1 && new_share == shareorig
                     % Nothing to do, at this point exo_simul(:, simperiods) == exoorig(:, simperiods)
                 else
-                    exo_simul(simperiods,:) = exobase(simperiods,:);
+                    for p = 1:periods % only the exogenous variables that the controlled paths leave free: the others keep their shocks
+                        ids = controlled_paths_by_period(p).endogenize_id;
+                        exo_simul(simperiods(p),ids) = exobase(simperiods(p),ids);
+                    end
                 end
             end
         end
```

With the patch:

```
== homotopy
CASE 1: status 1; e_y in period 2: 0.300000; y in period 2: 1.576355; c in period 2: 1.600000
```
