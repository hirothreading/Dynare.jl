# Manual, `identification`: two options that don't do what the manual says

## Summary
1. `tol_rank`: the manual gives the default 1.e-10. The code uses `'robust'`, MATLAB's own tolerance of `rank`, about 1e-14 here. This can change which parameters are reported.
2. `no_identification_moments` ("Disables computations of identification check based on Iskrev (2010)'s J") has no effect unless `no_identification_strength` is given too. The same holds for `no_identification_reducedform`, and for both with `advanced=1`.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare manual_identification -DCASE=1` (to 3):

```
// Options of identification: CASE=1 the default of tol_rank; CASE=2 no_identification_moments; CASE=3 no_identification_moments with
// no_identification_strength; CASE=4, 5 the option periods where the analytic Hessian is available (50 and 300).
@#ifndef CASE
@#define CASE = 1
@#endif
var y c;
varobs y c;
varexo e u;
parameters rho a;
rho = 0.8; a = 0.3;
model(linear);
y = rho*y(-1) + e;
c = a*c(-1) + u;
end;
shocks;
var e; stderr 1;
var u; stderr 1;
end;
steady;
estimated_params;
rho, 0.8, beta_pdf, 0.8, 0.05;
a, 0.3, beta_pdf, 0.3, 0.1;
end;
@#if CASE == 1
identification(nograph);
@#elseif CASE == 2
identification(nograph, no_identification_moments);
@#elseif CASE == 3
identification(nograph, no_identification_moments, no_identification_strength);
@#elseif CASE == 4
identification(nograph, periods=50);
@#else
identification(nograph, periods=300);
@#endif
verbatim;
r = load([M_.dname '/identification/' M_.fname '_identif.mat']);
fprintf('CHECK CASE @{CASE}: the check by the moments was computed: %d\n', isfield(r.ide_moments_point, 'rank'));
if isfield(r.ide_hess_point, 'AHess')
    fprintf('CHECK   from the analytic Hessian: %d; information on rho %.2f, on a %.2f\n', r.ide_hess_point.flag_score, diag(r.ide_hess_point.AHess));
end
end;
```

Output (the prefix `CHECK` of each line is left out):

```
== manual_identification -DCASE=1
    Tolerance level for rank computations:                 robust
CASE 1: the check by the moments was computed: 1
  from the analytic Hessian: 1; information on rho 823.58, on a 309.59
== manual_identification -DCASE=2 (no_identification_moments)
CASE 2: the check by the moments was computed: 1
  from the analytic Hessian: 1; information on rho 823.58, on a 309.59
== manual_identification -DCASE=3 (with no_identification_strength)
CASE 3: the check by the moments was computed: 0
```

## Analysis
`matlab/+identification/run.m`:

- line 139: `options_ident = set_default_option(options_ident,'tol_rank','robust');`
- lines 180-183: with the comment "overwrite setting, as identification strength and advanced need both reducedform and moments criteria", the two options are set back to 0.

The strength is computed by default, so the second option alone never works.

## Suggested fix
In the manual: the default of `tol_rank`, and a sentence on the two options. Or a message from `run.m` when it overrides an option that the user gave.
