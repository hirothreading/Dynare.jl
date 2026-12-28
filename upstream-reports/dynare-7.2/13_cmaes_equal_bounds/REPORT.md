# CMA-ES (`opt_algo=9`, `mode_compute=9`): endless loop when one parameter has equal bounds

## Summary
With equal lower and upper bounds for one of several parameters (a way to hold it fixed), `dynare_minimize_objective.m` never reaches `cmaes`.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare equal_bounds`:

```
// OSR with CMA-ES (opt_algo = 9) and equal bounds for one of the two parameters (gy is kept at 0.5).
var pi y i;
varexo e;
parameters g gy;
g = 1.5; gy = 0.5;
model(linear);
pi = 0.99*pi(+1) + 0.1*y + e;
y = y(+1) - (i - pi(+1));
i = g*pi + gy*y;
end;
shocks;
var e; stderr 1;
end;
optim_weights;
pi 1;
y 1;
end;
osr_params g gy;
osr_params_bounds;
g, 1.1, 3;
gy, 0.5, 0.5;
end;
osr(order=1, irf=0, nograph, opt_algo=9);
```

It prints the initial value of the objective and then nothing; it was stopped after 120 seconds. The loop alone, with a limit on its steps (`h0_loop.m`):

```matlab
% The loop of dynare_minimize_objective.m (case 9, lines 473-477) on these bounds, with a limit on its steps
bounds = [1.1 3; 0.5 0.5];
H0 = (bounds(:,2)-bounds(:,1))*0.2;
H0(~isfinite(H0)) = 0.01;
steps = 0;
while max(H0)/min(H0)>1e6 && steps < 1e6
    H0(H0==max(H0))=0.9*H0(H0==max(H0));
    steps = steps+1;
end
fprintf('CHECK after %d steps: H0 = [%g %g], max(H0)/min(H0) = %g\n', steps, H0(1), H0(2), max(H0)/min(H0));
```

```
== dynare equal_bounds (stopped after 120 s)
OPTIMAL SIMPLE RULE
OSR: Initial value of the objective function: 1.65289
== h0_loop
after 1000000 steps: H0 = [2.47033e-323 0], max(H0)/min(H0) = Inf
```

## Analysis
`matlab/optimization/dynare_minimize_objective.m`, lines 473-477:

```matlab
    H0 = (bounds(:,2)-bounds(:,1))*0.2;
    H0(~isfinite(H0)) = 0.01;
    while max(H0)/min(H0)>1e6 %make sure initial search volume (SIGMA) is not badly conditioned
        H0(H0==max(H0))=0.9*H0(H0==max(H0));
    end
```

With a zero in `H0` the ratio stays infinite while the largest element shrinks to the smallest positive numbers, where `0.9*x` rounds back to `x`.

## Suggested fix
Reject equal bounds with an error before the loop, or hold such a parameter fixed and leave it out of the search (`cmaes` needs a positive initial standard deviation). Not patched here, since it is a choice of behaviour.

## A related point in the same case 9: the warnings are not turned off
Lines 521-522 turn off `CMAES:NonfinitenessRange` and `CMAES:InitialSigma`. `cmaes.m` issues the first as `Dynare:CMAES:nonFiniteFitnessRange` (line 975) and the second without identifier (lines 602 and 609), so both are displayed. With `warnings.m` and `warn_objective.m`:

```matlab
% Warnings of cmaes.m that dynare_minimize_objective.m means to turn off: bounds of very different width (first
% warning) and an objective that is Inf in a part of the box (second warning).
% Run: addpath <dynare>/matlab; dynare_config; warnings
options_ = default_option_values(struct('dname', 'w', 'fname', 'w', 'bytecode', false, 'block', false));
rng(1);
x = dynare_minimize_objective(@warn_objective, [0.1; 1e6], 9, options_, [0 1; 0 1e7], {'a'; 'b'}, [], []);
fprintf('CHECK x = %g %g\n', x);
```

```matlab
function f = warn_objective(x)
f = sum((x(:)./[1; 1e7] - 0.2).^2);
if x(1) >= 0.5, f = Inf; end
end
```

```
== warnings (the first line of each warning displayed, and the result)
Warning: Initial SIGMA is, in at least one coordinate, much smaller than the
Warning: Non-finite fitness range
Warning: Non-finite fitness range
x = 0.200012 1.99998e+06
```
