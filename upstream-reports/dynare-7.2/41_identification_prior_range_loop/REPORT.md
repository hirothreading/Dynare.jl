# `identification(prior_mc=N, prior_range=1)` never ends with a prior whose support is infinite

## Summary
With `prior_range=1` the draws should be uniform between the bounds given by `prior_trunc`. They are drawn between the bounds of the *support* instead. For a gamma or normal prior these are infinite, and the command never ends.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare prior_range` (a gamma prior) and `dynare prior_range -DCASE=2` (a normal prior); both were stopped after a minute, with the last line "Monte Carlo Testing":

```
// identification with prior_range=1 (uniform draws from the prior range) and a prior with an infinite support:
//   CASE=1: a gamma prior, support [0, Inf);  CASE=2: a normal prior.
@#ifndef CASE
@#define CASE = 1
@#endif
var y x;
varobs y x;
varexo e u;
parameters rho mu sig;
rho = 0.5; mu = 0.2; sig = 1;
model;
x = rho*x(-1) + e;
y = mu + x + sig*u;
end;
steady_state_model;
x = 0;
y = mu;
end;
shocks;
var e; stderr 1;
var u; stderr 1;
end;
estimated_params;
rho, beta_pdf, 0.5, 0.1;
@#if CASE == 1
sig, gamma_pdf, 1, 0.2;
@#else
mu, normal_pdf, 0.2, 0.1;
@#endif
end;
identification(prior_mc=5, prior_range=1, prior_trunc=0.05, nograph);
verbatim;
fprintf('CHECK CASE @{CASE}: the command ended\n');
end;
```

Output (the prefix `CHECK` of each line is left out):

```
== prior_range
STOPPED after 61 s by the script that ran it, without further output
== prior_range -DCASE=2
STOPPED after 61 s by the script that ran it, without further output
```

## Analysis
`matlab/@dprior/draw.m`, lines 37-43:

```matlab
if o.isuniform
    p(o.iduniform) = rand(length(o.iduniform),1).*(o.p4(o.iduniform)-o.p3(o.iduniform)) + o.p3(o.iduniform);
    oob = find( (p(o.iduniform)>o.ub(o.iduniform)) | (p(o.iduniform)<o.lb(o.iduniform)));
    while ~isempty(oob)
```

`p3` and `p4` are the bounds of the support, `lb` and `ub` those of `prior_trunc`. With `p4 = Inf` every draw is `Inf`, above `ub`, and the `while` loop goes on for ever. With `p3 = -Inf` and `p4 = Inf` a draw is `NaN`, which is not above `ub`: it is returned, no model solves at it, and the loop over the draws in `+identification/run.m` (line 557) never reaches `SampleSize`.

## Proposed fix
Draw between `lb` and `ub`. For a prior that is uniform itself this is the same distribution as drawing in the support and rejecting. With `prior_trunc=0` (the default) and an infinite support there is no uniform distribution: an error would be needed, not in the patch.

```diff
--- a/matlab/@dprior/draw.m
+++ b/matlab/@dprior/draw.m
@@ -35,10 +35,10 @@
 
 p = NaN(rows(o.lb), 1);
 if o.isuniform
-    p(o.iduniform) = rand(length(o.iduniform),1).*(o.p4(o.iduniform)-o.p3(o.iduniform)) + o.p3(o.iduniform);
+    p(o.iduniform) = rand(length(o.iduniform),1).*(o.ub(o.iduniform)-o.lb(o.iduniform)) + o.lb(o.iduniform);
     oob = find( (p(o.iduniform)>o.ub(o.iduniform)) | (p(o.iduniform)<o.lb(o.iduniform)));
     while ~isempty(oob)
-        p(o.iduniform) = rand(length(o.iduniform), 1).*(o.p4(o.iduniform)-o.p3(o.iduniform)) + o.p3(o.iduniform);
+        p(o.iduniform) = rand(length(o.iduniform), 1).*(o.ub(o.iduniform)-o.lb(o.iduniform)) + o.lb(o.iduniform);
         oob = find( (p(o.iduniform)>o.ub(o.iduniform)) | (p(o.iduniform)<o.lb(o.iduniform)));
     end
 end
```

With the patch:

```
== prior_range
CASE 1: the command ended
== prior_range -DCASE=2
CASE 2: the command ended
```
