# IRF matching: the comparison table shows the numbers beside the wrong names, and duplicate periods are not detected

## Summary
1. The table "Comparison of matched data IRFs and model IRFs" has the names in the order of the `matched_irfs` block and the numbers in the order shocks, `varobs`, periods. Whenever the two orders differ the reader sees the response of one variable under the name of another.
2. The check for a period given twice looks at the last element of `periods` only. The later value silently replaces the first.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare irf_names` and `dynare irf_names -DDUPLICATE=1`:

```
// The table that method_of_moments(mom_method=irf_matching) prints. In the block the responses of c come first, varobs begins with y.
// DUPLICATE=1: period 2 is given twice for c, with two values.
@#ifndef DUPLICATE
@#define DUPLICATE = 0
@#endif
var y c;
varobs y c;
varexo e;
parameters rho a;
rho = 0.8; a = 0.5;
model(linear);
y = rho*y(-1) + e;
c = a*y;
end;
shocks;
var e; stderr 1;
end;
estimated_params;
rho, 0.8, 0, 0.99;
end;
matched_irfs;
@#if DUPLICATE
var c; varexo e; periods 1:2 2; values 0.5 0.7;
@#else
var c; varexo e; periods 1:2; values 0.5;
@#endif
var y; varexo e; periods 1:2; values 0.9;
end;
method_of_moments(mom_method=irf_matching, mode_compute=0, cova_compute=0, nograph);
verbatim;
fprintf('CHECK DUPLICATE=@{DUPLICATE}: responses of c in the model: %.4f %.4f, of y: %.4f %.4f\n', 0.5, 0.5*0.8, 1, 0.8);
fprintf('CHECK data used, in the order of varobs: %s\n', mat2str(oo_.mom.data_moments', 4));
end;
```

Output (the prefix `CHECK` of each line is left out):

```
== irf_names
IRF             Data      Model
c e (1)    0.9000000  1.0000000
c e (2)    0.9000000  0.8000000
y e (1)    0.5000000  0.5000000
y e (2)    0.5000000  0.4000000
DUPLICATE=0: responses of c in the model: 0.5000 0.4000, of y: 1.0000 0.8000
data used, in the order of varobs: [0.9 0.9 0.5 0.5]
== irf_names -DDUPLICATE=1
IRF             Data      Model
c e (1)    0.9000000  1.0000000
c e (2)    0.9000000  0.8000000
c e (2)    0.5000000  0.5000000
y e (1)    0.7000000  0.4000000
DUPLICATE=1: responses of c in the model: 0.5000 0.4000, of y: 1.0000 0.8000
data used, in the order of varobs: [0.9 0.9 0.5 0.7]
```

In the first table the data of `c` are 0.5 and those of `y` are 0.9.

## Analysis
1. `matlab/+mom/display_comparison_moments_irfs.m`, lines 46-60, builds the labels in a loop over the rows of `M_.matched_irfs`. The moments are taken with `options_mom_.mom.irfIndex` from an array periods x observed variables x shocks (`objective_function.m`, line 315), so they come in that order.

2. `matlab/+mom/matched_irfs_blocks.m`, line 97, "overall check for unique periods", tests `irf_periods`, the variable of the last pass of the loop above it, in the place of `IRF_PERIODS`, which collects all of them.

## Proposed fix
```diff
--- a/matlab/+mom/matched_irfs_blocks.m
+++ b/matlab/+mom/matched_irfs_blocks.m
@@ -94,7 +94,7 @@
         IRF_VALUES = [IRF_VALUES; irf_values(:)];
         IRF_WEIGHTS = [IRF_WEIGHTS; irf_weights(:)];
     end
-    if length(unique(irf_periods)) < length(irf_periods) % overall check for unique periods
+    if length(unique(IRF_PERIODS)) < length(IRF_PERIODS) % overall check for unique periods
         error('method_of_moments: You specified an IRF matching involving variable %s and shock %s, but there were duplicate ''periods'' in the specification!',endo_names{id_var},exo_names{id_shock});
     end
     for hh = 1:length(IRF_PERIODS)
--- a/matlab/+mom/display_comparison_moments_irfs.m
+++ b/matlab/+mom/display_comparison_moments_irfs.m
@@ -42,21 +42,11 @@
 if strcmp(options_mom_.mom.mom_method,'IRF_MATCHING')
     titl = upper('Comparison of matched data IRFs and model IRFs');
     headers = {'IRF','Data','Model'};
-    idx = 1;
-    for jj = 1:size(M_.matched_irfs,1)
-        irf_varname = M_.matched_irfs{jj,1};
-        irf_shockname = M_.matched_irfs{jj,2};
-        % note that periods can span over multiple rows
-        IRF_PERIODS = [];
-        for kk = 1:size(M_.matched_irfs{jj,3},1)
-            irf_periods = M_.matched_irfs{jj,3}{kk,1};
-            IRF_PERIODS = [IRF_PERIODS; irf_periods(:)];
-        end
-        for hh = 1:length(IRF_PERIODS)
-            labels{idx,1} = sprintf('%s %s (%u)',irf_varname,irf_shockname,IRF_PERIODS(hh));
-            labels_TeX{idx,1} = sprintf('%s %s (%u)',M_.endo_names_tex{ismember(M_.endo_names,irf_varname)},M_.exo_names_tex{ismember(M_.exo_names,irf_shockname)},IRF_PERIODS(hh));
-            idx = idx+1;
-        end
+    % the moments are in the order of irfIndex: periods, then observed variables, then shocks
+    [irf_period,id_varobs,id_shock] = ind2sub([options_mom_.irf,length(options_mom_.varobs_id),M_.exo_nbr],options_mom_.mom.irfIndex);
+    for idx = 1:length(irf_period)
+        labels{idx,1} = sprintf('%s %s (%u)',M_.endo_names{options_mom_.varobs_id(id_varobs(idx))},M_.exo_names{id_shock(idx)},irf_period(idx));
+        labels_TeX{idx,1} = sprintf('%s %s (%u)',M_.endo_names_tex{options_mom_.varobs_id(id_varobs(idx))},M_.exo_names_tex{id_shock(idx)},irf_period(idx));
     end
 else
     titl = ['Comparison of matched data moments and model moments (',options_mom_.mom.mom_method,')'];
```

With the patch:

```
== irf_names
IRF             Data      Model
y e (1)    0.9000000  1.0000000
y e (2)    0.9000000  0.8000000
c e (1)    0.5000000  0.5000000
c e (2)    0.5000000  0.4000000
DUPLICATE=0: responses of c in the model: 0.5000 0.4000, of y: 1.0000 0.8000
data used, in the order of varobs: [0.9 0.9 0.5 0.5]
== irf_names -DDUPLICATE=1
ERROR: method_of_moments: You specified an IRF matching involving variable c and shock e, but there were duplicate 'periods' in the specification!
```
