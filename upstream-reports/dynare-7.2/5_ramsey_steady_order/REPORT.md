# Ramsey steady state with several instruments: fails (info 81) depending on the order in which the variables are declared

## Summary
With two or more instruments, `dyn_ramsey_static.m` can return a residual that is a constant, so that `steady` stops with "The solution to the static first order conditions for optimal policy could not be found", although the steady state exists. Whether this happens depends only on the order in which the endogenous variables are declared.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare ramsey_order` (`z` declared first) and `dynare ramsey_order -DZFIRST=0` (`z` declared last):

```
// Ramsey problem of a growth model with two instruments (k and n). The two files differ only in the order in which the
// variables are declared: ZFIRST=1 (default) declares z first, -DZFIRST=0 declares it last.
@#ifndef ZFIRST
@#define ZFIRST=1
@#endif
@#if ZFIRST
var z c k n y;
@#else
var c k n y z;
@#endif
varexo e;
parameters alpha delta rho beta chi eta;
alpha = 0.33; delta = 0.1; rho = 0.9; beta = 0.96; chi = 1.2; eta = 1.5;
model;
y = exp(z)*k(-1)^alpha*n^(1-alpha);
c + k = y + (1-delta)*k(-1);
z = rho*z(-1) + e;
end;
steady_state_model;
z = 0;
y = k^alpha*n^(1-alpha);
c = y - delta*k;
end;
initval;
k = 8;
n = 0.7;
end;
shocks;
var e; stderr 0.01;
end;
planner_objective ln(c) - chi*n^(1+eta)/(1+eta);
ramsey_model(instruments=(k,n), planner_discount=beta);
steady;

verbatim;
for name = {'c', 'k', 'n', 'y', 'z'}
    fprintf('CHECK %s = %.8f\n', name{1}, oo_.steady_state(strcmp(name{1}, M_.endo_names)));
end
end;
```

Output (the prefix `CHECK` of each line is left out):

```
== dynare ramsey_order
c = 1.02455917
k = 3.11139028
n = 0.88069577
y = 1.33569820
z = 0.00000000
== dynare ramsey_order -DZFIRST=0
ERROR: Ramsey: The solution to the static first order conditions for optimal policy could not be found. Either the model doesn't have a steady state, there are an infinity of steady states,  or the guess values are too far from the solution
in print_info line 33
in steady line 143
in driver line 397
```

## Analysis
`matlab/optimal_policy/dyn_ramsey_static.m`, lines 152-154, for more than one instrument:

```matlab
    [~,r] = qr([A y]');
    k = size(A,1)+(1-inst_nbr:0);
    r1 = r(end,k)';
```

`A` has one row per first order condition and one column per constraint (multiplier). The columns of `[A y]'` are thus the first order conditions, in the order of declaration of the variables, and `qr` does not pivot here. The last row of `R` measures how far the last `inst_nbr` conditions are from being solved *given that the first ones determine the multipliers*. If the first `size(A,2)` rows of `A` are rank deficient (above: the conditions for `c`, `k` and `n` do not involve the multiplier of the equation of `z`), the last direction of the orthogonal basis is the one of that multiplier, and `r(end,k)` holds coefficients of `A`, which do not depend on the residuals `y`. The solver gets a constant residual and finds nothing.

## Proposed fix
Put first the rows of `A` that determine the multipliers:

```diff
--- a/matlab/optimal_policy/dyn_ramsey_static.m	2026-12-28 00:45:56
+++ b/matlab/optimal_policy/dyn_ramsey_static.m	2026-12-28 00:45:56
@@ -149,7 +149,10 @@
 if inst_nbr == 1
     r1 = sqrt(resids1'*resids1);
 else
-    [~,r] = qr([A y]');
+    % put first the rows of A that determine the multipliers (column pivoting of A'), so that the last row of
+    % the R factor is the residual of the other first order conditions, whatever the order of declaration
+    [~,~,p] = qr(full(A)',0);
+    [~,r] = qr([A(p,:) y(p)]');
     k = size(A,1)+(1-inst_nbr:0);
     r1 = r(end,k)';
 end
```

With the patch, both orders:

```
== dynare ramsey_order
c = 1.02455933
k = 3.11139182
n = 0.88069586
y = 1.33569851
z = 0.00000000
== dynare ramsey_order -DZFIRST=0
c = 1.02455933
k = 3.11139182
n = 0.88069586
y = 1.33569851
z = 0.00000000
```

The last digits differ from those of the run without the patch that succeeds: the solver stops at its tolerance on a differently scaled residual. The patch was tested on this model only.

## A related fault of the installed example `examples/optimal_policy/nk_ramsey_osr.mod`
Line 167 of the example, in the `steady_state_model` block, reads `(1-beta)*(pi-1)*pi` where the firm's first order condition has `phi*(1-beta)*(pi-1)*pi`: the factor `phi` is missing. With `pi = 1` the term is zero, so the file works with its `initval` (`R=1/beta-1`). With another start for the instrument, `R=0.02` on line 185:

```
== dynare nk_ramsey_osr (R=0.02)
ERROR: Ramsey: The steady state file does not solve the static first order conditions conditional on the instruments.
== the same with phi*(1-beta) in line 167
Approximated value of unconditional welfare:  -51.15717738
```
