# `discretionary_policy`: with one equation and several instruments, the first instrument is taken for the lagged one

## Summary
In a model with a single equation (besides the instrument rules) and two or more instruments, the lag of an instrument other than the first is lost: the policy rule is wrong, without any message.

This fault is entry #324 of the bug list of pydynare, a Python port of Dynare (`DYNARE_BUGS.md` in github.com/harry-jackson/pydynare), found there under Octave. It is confirmed here with MATLAB.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare lagged_instrument` and `dynare lagged_instrument -DIDLE=1`. The second adds an equation for a variable `v` that enters neither the objective nor the first equation, so both files pose the same problem.

```
// One equation, two instruments (r and s); only s, the second one, appears with a lag.
// -DIDLE=1 adds an unrelated equation, which changes nothing in the problem.
@#ifndef IDLE
@#define IDLE=0
@#endif
var r x s
@#if IDLE
    v
@#endif
;
varexo ex;
model(linear);
x = 0.5*x(+1) + 0.4*x(-1) - 0.7*r - 0.3*s - 0.35*s(-1) + ex;
@#if IDLE
v = 0.5*v(-1) + 0.1*ex;
@#endif
end;
shocks;
var ex; stderr 1;
end;
planner_objective x^2 + 0.2*r^2 + 0.5*s^2;
discretionary_policy(instruments=(r, s), irf=0, planner_discount=0.98, discretionary_tol=1e-12, nograph, noprint);

verbatim;
states = M_.endo_names(oo_.dr.order_var(M_.nstatic+(1:M_.nspred)));
states = states(~strcmp(states, 'v'));
for name = {'r', 's', 'x'}
    i = oo_.dr.inv_order_var(strcmp(name{1}, M_.endo_names));
    for k = 1:numel(states)
        j = find(strcmp(states{k}, M_.endo_names(oo_.dr.order_var(M_.nstatic+(1:M_.nspred)))));
        fprintf('CHECK %s on %s(-1): %10.6f\n', name{1}, states{k}, oo_.dr.ghx(i, j));
    end
    fprintf('CHECK %s on ex   : %10.6f\n', name{1}, oo_.dr.ghu(i, 1));
end
end;
```

Output (the prefix `CHECK` of each line is left out):

```
== dynare lagged_instrument
r on s(-1):   0.000000
r on x(-1):   0.401137
r on ex   :   1.002842
s on s(-1):   0.000000
s on x(-1):   0.068766
s on ex   :   0.171916
x on s(-1):   0.000000
x on x(-1):   0.103980
x on ex   :   0.259951
== dynare lagged_instrument -DIDLE=1
r on s(-1):  -0.341921
r on x(-1):   0.390767
r on ex   :   0.976916
s on s(-1):  -0.069842
s on x(-1):   0.079820
s on ex   :   0.199549
x on s(-1):  -0.091276
x on x(-1):   0.104316
x on ex   :   0.260789
```

The first rule does not respond to `s(-1)`; the second, which is right, does.

## Analysis
`matlab/discretionary_policy/discretionary_policy_engine.m`, lines 218-220 (`GetDennisMatrices`):

```matlab
A6=-AAlag(:,instr_id);
aux=any(A6);
AuxiliaryVariables_nbr=sum(aux);
```

With one equation `A6` is a row vector, and `any` of a row vector is a scalar, not one flag per instrument. `aux` is then `true`, and `instr_id(aux)` is the first instrument, whichever instrument has the lag.

## Proposed fix
```diff
--- a/matlab/discretionary_policy/discretionary_policy_engine.m	2026-12-28 00:45:57
+++ b/matlab/discretionary_policy/discretionary_policy_engine.m	2026-12-28 00:45:57
@@ -216,7 +216,7 @@
 Q=bigw(instr_id,instr_id);
 % Adjust for possible lags in instruments by creating auxiliary equations
 A6=-AAlag(:,instr_id);
-aux=any(A6);
+aux=any(A6,1);
 AuxiliaryVariables_nbr=sum(aux);
 ny=eq_nbr;
 m=eq_nbr+AuxiliaryVariables_nbr;
```

With the patch, the file without the extra equation:

```
== dynare lagged_instrument
r on s(-1):  -0.341921
r on x(-1):   0.390767
r on ex   :   0.976916
s on s(-1):  -0.069842
s on x(-1):   0.079820
s on ex   :   0.199549
x on s(-1):  -0.091276
x on x(-1):   0.104316
x on ex   :   0.260789
```
