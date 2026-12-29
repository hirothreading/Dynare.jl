# SMM with `bounded_shock_support`: large positive measurement errors are not trimmed

## Summary
The option trims the simulated shocks to two standard deviations on both sides. For the measurement errors the lower side is trimmed twice and the upper one never, so their distribution is not symmetric.

This fault is entry 452 of the bug list of pydynare, a Python port of Dynare (`DYNARE_BUGS.md` in github.com/harry-jackson/pydynare), found there under Octave. It is confirmed here with MATLAB.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare bounded`:

```
// The simulated measurement errors of SMM with bounded_shock_support, which "trims shocks in simulations to +- 2 standard deviations" (manual).
var y x;
varobs y;
varexo e;
parameters rho;
rho = 0.5;
model(linear);
y = rho*y(-1) + e;
x = 0.3*y;
end;
shocks;
var e; stderr 1;
var y; stderr 0.5;
end;
verbatim;
t = (1:200)';
writetable(table(sin(t) + 0.3*cos(2.1*t), 'VariableNames', {'y'}), 'data1.csv');
end;
estimated_params;
rho, 0.5, -0.9, 0.9;
end;
matched_moments;
y*y;
y*y(-1);
end;
method_of_moments(mom_method=SMM, datafile='data1.csv', order=1, bounded_shock_support, mode_compute=0, nograph);
verbatim;
r = load([M_.dname '/method_of_moments/' M_.fname '_mom_results.mat'], 'options_mom_');
s = r.options_mom_.mom;
fprintf('CHECK standardized structural shocks: smallest %.4f, largest %.4f\n', min(s.shock_series), max(s.shock_series));
fprintf('CHECK standardized measurement errors: smallest %.4f, largest %.4f; mean %.4f\n', min(s.ME_shock_series), max(s.ME_shock_series), mean(s.ME_shock_series));
end;
```

Output (the prefix `CHECK` of each line is left out):

```
== bounded
standardized structural shocks: smallest -2.0000, largest 2.0000
standardized measurement errors: smallest -2.0000, largest 3.4734; mean 0.0062
```

## Analysis
`matlab/+mom/run.m`, lines 473-476:

```matlab
        temp_shocks(temp_shocks>2) = 2;
        temp_shocks(temp_shocks<-2) = -2;
        temp_shocks_ME(temp_shocks_ME<-2) = -2;
        temp_shocks_ME(temp_shocks_ME<-2) = -2;
```

## Proposed fix
```diff
--- a/matlab/+mom/run.m
+++ b/matlab/+mom/run.m
@@ -472,7 +472,7 @@
     if options_mom_.mom.bounded_shock_support == 1
         temp_shocks(temp_shocks>2) = 2;
         temp_shocks(temp_shocks<-2) = -2;
-        temp_shocks_ME(temp_shocks_ME<-2) = -2;
+        temp_shocks_ME(temp_shocks_ME>2) = 2;
         temp_shocks_ME(temp_shocks_ME<-2) = -2;
     end
     options_mom_.mom.shock_series = temp_shocks;
```

With the patch:

```
== bounded
standardized structural shocks: smallest -2.0000, largest 2.0000
standardized measurement errors: smallest -2.0000, largest 2.0000; mean -0.0030
```
