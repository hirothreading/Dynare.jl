# Restarting an estimation: `mh_initialize_from_previous_mcmc` stops with several chains, and two kinds of mode file stop with an unrelated error

## Summary
1. `mh_initialize_from_previous_mcmc` works with one chain only. With two it stops with `Scalar structure required for this assignment`.
2. A `mode_file` written by a run with `cova_compute=0` has no Hessian. Used with `mode_compute=0`, it stops the table of results with `Arrays have incompatible sizes for this operation`.
3. A `mode_file` of an old version of Dynare, without the variable `parameter_names`, stops with `Unrecognized field name "parameter_names"` if the number of parameters has changed.

The first two are entries 363 and 472 of the bug list of pydynare, a Python port of Dynare (`DYNARE_BUGS.md` in github.com/harry-jackson/pydynare), found there under Octave and confirmed here with MATLAB.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare restart -DCASE=1` (two chains), `-DCASE=2` (one chain), `-DCASE=3` (no Hessian), `-DCASE=4` (old mode file):

```
// Restarting an estimation from the files of an earlier one.
//   CASE=1: mh_initialize_from_previous_mcmc with two chains;  CASE=2: with one chain;
//   CASE=3: a mode_file without Hessian (written with cova_compute=0), mode_compute=0;
//   CASE=4: a mode_file without the variable parameter_names (written by an old version of Dynare) with another number of parameters.
@#ifndef CASE
@#define CASE = 1
@#endif
@#define CHAINS = 2
@#if CASE == 2
@#define CHAINS = 1
@#endif
var y c;
varobs y c;
varexo e u;
parameters rho a;
rho = 0.8; a = 0.5;
model(linear);
y = rho*y(-1) + e;
c = a*y + 0.3*c(-1) + u;
end;
shocks;
var e; stderr 1;
var u; stderr 0.8;
end;
stoch_simul(order=1, periods=200, irf=0, nomoments, noprint);
verbatim;
writetable(array2table(oo_.endo_simul', 'VariableNames', {'y', 'c'}), 'data1.csv');
end;
estimated_params;
rho, 0.8, beta_pdf, 0.8, 0.1;
a, 0.5, normal_pdf, 0.5, 0.3;
end;
@#if CASE < 3
estimation(datafile='data1.csv', order=1, mode_compute=4, silent_optimizer, mh_replic=100, mh_nblocks=@{CHAINS}, plot_priors=0, nodiagnostic, nograph);
verbatim;
copyfile('restart', 'earlier/restart');
end;
estimation(datafile='data1.csv', order=1, mode_compute=4, silent_optimizer, mh_replic=100, mh_nblocks=@{CHAINS}, plot_priors=0, nodiagnostic, nograph,
           mh_initialize_from_previous_mcmc, mh_initialize_from_previous_mcmc_directory='earlier/restart');
@#endif
@#if CASE == 3
estimation(datafile='data1.csv', order=1, mode_compute=4, silent_optimizer, cova_compute=0, mh_replic=0, plot_priors=0, nograph);
verbatim;
options_.cova_compute = 1;
end;
estimation(datafile='data1.csv', order=1, mode_compute=0, mode_file='restart/Output/restart_mode', mh_replic=0, plot_priors=0, nograph);
@#endif
@#if CASE == 4
verbatim;
xparam1 = 0.8; hh = 1; save('old_mode.mat', 'xparam1', 'hh');
end;
estimation(datafile='data1.csv', order=1, mode_compute=4, silent_optimizer, mode_file='old_mode', mh_replic=0, plot_priors=0, nograph);
@#endif
verbatim;
fprintf('CHECK CASE @{CASE}: the estimation ended\n');
end;
```

Output (the prefix `CHECK` of each line is left out):

```
== restart -DCASE=1
ERROR: Scalar structure required for this assignment.
  in posterior_sampler_initialization line 316
  in posterior_sampler line 60
  in dynare_estimation_1 line 457
== restart -DCASE=2
CASE 2: the estimation ended
== restart -DCASE=3
ERROR: Arrays have incompatible sizes for this operation.
  in display_estimation_results_table line 43
  in dynare_estimation_1 line 383
  in dynare_estimation line 105
== restart -DCASE=4
ERROR: Unrecognized field name "parameter_names".
  in check_mode_file line 46
  in dynare_estimation_init line 243
  in dynare_estimation_1 line 124
```

## Analysis
1. `matlab/estimation/posterior_sampler_initialization.m`, lines 314-320:

```matlab
        record.InitialSeeds = record0.LastSeeds;
        if isfield(record0.InitialSeeds,'algo')
            record.InitialSeeds.algo = record0.InitialSeeds.algo;
        end
```

`InitialSeeds` has one element per chain.

2. `display_estimation_results_table.m`, line 43, divides the estimates by standard deviations that are empty.

3. `check_mode_file.m`, lines 40-59 and 71-91, uses `mode_file.parameter_names` in its messages when the numbers of parameters differ. Only the branch for equal numbers (line 115) tests whether the field exists.

## Proposed fix
For the first. The two others need a clear error.

```diff
--- a/matlab/estimation/posterior_sampler_initialization.m
+++ b/matlab/estimation/posterior_sampler_initialization.m
@@ -313,10 +313,10 @@
     if options_.mh_initialize_from_previous_mcmc.status
         record.InitialSeeds = record0.LastSeeds;
         if isfield(record0.InitialSeeds,'algo')
-            record.InitialSeeds.algo = record0.InitialSeeds.algo;
+            [record.InitialSeeds.algo] = record0.InitialSeeds.algo;
         end
         if isfield(record0.InitialSeeds,'global_stream')
-            record.InitialSeeds.global_stream = record0.InitialSeeds.global_stream;
+            [record.InitialSeeds.global_stream] = record0.InitialSeeds.global_stream;
         end
     else
         for j=1:NumberOfBlocks
```

With the patch:

```
== restart -DCASE=1
CASE 1: the estimation ended
```
