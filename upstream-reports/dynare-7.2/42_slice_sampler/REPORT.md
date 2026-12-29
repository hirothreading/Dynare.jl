# Slice sampler: endless loop near a bound without solution, and `use_prior_draws` stops when it is needed

## Summary
1. When the slice extends to a bound of a parameter and the model has no solution at the bound but has one very close to it, `slice_sampler.m` never returns.
2. The option `use_prior_draws` stops with `Unrecognized function or variable 'best_candidate'` when the initial draw has no solution. The manual recommends the option for this case ("Particularly useful if the initial draw is infeasible").

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare_config; slice_loop` calls the sampler for one draw of one parameter:

```matlab
% slice_sampler.m with one parameter, uniform on [-1, 1], and a density that is nearly flat but has no solution within 1e-7 of the bounds.
% The density stops the sampler with an error after 5000 evaluations. Run: addpath <dynare>/matlab; dynare_config; slice_loop
global EVALUATIONS
options = default_option_values(struct('dname', 'x', 'fname', 'x', 'bytecode', false, 'block', false));
mkdir('x/metropolis');
o = options.posterior_sampler_options.slice;     % the default options of the sampler, but for the step
o.W1 = 0.01*2;                                   % initial_step_size = 0.01, times the length of the interval
o.curr_block = 1;
o.use_prior_draws.mh_blck = false;
prior = struct('pshape', 5, 'p3', -1, 'p4', 1, 'p6', -1, 'p7', 1);
prior.name = {'a'};
for edge = [0 1]
    EVALUATIONS = 0;
    rng(1);
    try
        [x, ~, neval] = slice_sampler(@(x, varargin) slice_density(x, edge), 0, [-1 1], o, [], [], struct('prior_trunc', 1e-10), struct('dname', 'x'), [], prior);
        fprintf('CHECK no solution near the bounds: %d. One draw: %.4f, after %d evaluations\n', edge, x, neval);
    catch e
        fprintf('CHECK no solution near the bounds: %d. Stopped: %s\n', edge, e.message);
    end
end
% the option use_prior_draws, "Particularly useful if the initial draw is infeasible" (manual), from an infeasible point
o.use_prior_draws.status = true;
o.use_prior_draws.mh_blck = true;
EVALUATIONS = 0;
o.last_posterior = -slice_density(-1, 1);
EVALUATIONS = 0;
try
    x = slice_sampler(@(x, varargin) slice_density(x, 1), -1, [-1 1], o, [], [], struct('prior_trunc', 1e-10), struct('dname', 'x'), [], prior);
    fprintf('CHECK use_prior_draws from an infeasible start: draw %.4f\n', x);
catch e
    fprintf('CHECK use_prior_draws from an infeasible start: %s\n', e.message);
end
```

```matlab
function f = slice_density(x, edge)
% minus a log density that is nearly flat on (-1, 1); with edge = 1 it is Inf (no solution) within 1e-7 of the bounds
global EVALUATIONS
EVALUATIONS = EVALUATIONS + 1;
if EVALUATIONS > 5000, error('more than 5000 evaluations'); end
f = 0.001*x^2;
if edge && abs(x) > 1 - 1e-7, f = Inf; end
end
```

Output (the prefix `CHECK` of each line is left out):

```
== slice_loop
no solution near the bounds: 0. One draw: -0.9998, after 63 evaluations
no solution near the bounds: 1. Stopped: more than 5000 evaluations
use_prior_draws from an infeasible start: Unrecognized function or variable 'best_candidate'.
```

## Analysis
1. `matlab/estimation/slice_sampler.m`, lines 222-265 (and 268-311 for the upper end). After 30 steps the end of the interval is put on the bound, and if there is no solution there it is moved inside by `sqrt(eps)` at a time:

```matlab
    while(L > XLB)
        ...
        if neval(it)>30
            L=XLB;
            ...
            while (isinf(fxl) || isnan(fxl)) && icount<300
                icount = icount+1;
                L=L+sqrt(eps);
```

Now `L > XLB` again, so the outer loop goes on; the density at `L` is above the slice, `neval(it)` is above 30, and the end goes back to the bound.

2. Lines 134-161. With an infeasible start `fxsim = -Inf`, so `Z1 = -Inf`, and `while ilogpo2<Z1` with `ilogpo2 = -inf` is false at once: no draw is tried. Then `if ilogpo2>=Z1` is true and line 161 reads `best_candidate`, which doesn't exist.

## Proposed fix
```diff
--- a/matlab/estimation/slice_sampler.m
+++ b/matlab/estimation/slice_sampler.m
@@ -136,7 +136,7 @@
     Z1 = fxsim + log(rand(1,1));
     ilogpo2=-inf;
     nattempts=0;
-    while ilogpo2<Z1 && nattempts<10
+    while (ilogpo2<Z1 || isinf(ilogpo2)) && nattempts<10
         nattempts=nattempts+1;
         validate=false;
         while not(validate)
@@ -261,6 +261,7 @@
             if sampler_options.save_iter_info_file
                 save([varargin{4}.dname filesep 'metropolis/slice_iter_info_' fname],'mytxt','neval','it','theta','fxl')
             end
+            break % the end of the interval is final
         end
     end
     neval1 = neval(it);
@@ -307,6 +308,7 @@
             if sampler_options.save_iter_info_file
                 save([varargin{4}.dname filesep 'metropolis/slice_iter_info_' fname],'mytxt','neval','it','theta','fxr')
             end
+            break % the end of the interval is final
         end
     end
     % ------------------------------------------------------
```

With the patch:

```
== slice_loop
no solution near the bounds: 0. One draw: -0.9998, after 63 evaluations
no solution near the bounds: 1. One draw: -0.9998, after 63 evaluations
use_prior_draws from an infeasible start: draw -0.3089
```
