# `identification(prior_mc=N)`: six ordinary cases in which the sample stops with an unrelated error

## Summary
With more than one draw from the prior the command stops with an indexing or field-name error when: the reduced form is left out (`no_identification_reducedform`); `checks_via_subsets=1` is given; `normalize_jacobians=0`; the command has itself added lags to the moments; a row of a Jacobian is zero at one of the draws; the minimal system has another size at one of the draws.

Four of them are in the bug list of pydynare, a Python port of Dynare (`DYNARE_BUGS.md` in github.com/harry-jackson/pydynare, entries 106, 981, 978 and 826), found there under Octave and confirmed here with MATLAB.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare monte_carlo -DCASE=0` (runs) to `-DCASE=6`:

```
// identification(prior_mc=N) with N > 1 and ordinary options. x has no shock at the draws where theta < 0.
//  CASE=1 no_identification_reducedform; CASE=2 checks_via_subsets; CASE=3 normalize_jacobians=0; CASE=4 only y is observed, so that the command adds
//  lags; CASE=5 a variable without shock at some draws, so that a row of a Jacobian is zero; CASE=6 the minimal system
//  has another size at some draws; CASE=0 a sample that works.
@#ifndef CASE
@#define CASE = 0
@#endif
var y x;
varexo e u;
parameters rho theta mu sig;
rho = 0.5; theta = 0.3; mu = 0.2; sig = 0.4;
model;
x = rho*x(-1) + max(theta, 0)*e;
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
@#if CASE == 4
varobs y;
@#else
varobs y x;
@#endif
estimated_params;
rho, normal_pdf, 0.5, 0.1;
@#if CASE == 5
theta, normal_pdf, 0.3, 0.4;
@#elseif CASE == 6
theta, normal_pdf, -0.2, 0.4;
@#else
theta, normal_pdf, 0.3, 0.02;
@#endif
mu, normal_pdf, 0.2, 0.1;
sig, gamma_pdf, 0.4, 0.1;
end;
@#if CASE == 0
identification(prior_mc=10, tol_rank=1e-9, nograph);
@#endif
@#if CASE == 1
identification(prior_mc=10, tol_rank=1e-9, nograph, no_identification_strength, no_identification_reducedform);
@#endif
@#if CASE == 2
identification(prior_mc=10, tol_rank=1e-9, nograph, checks_via_subsets=1);
@#endif
@#if CASE == 3
identification(prior_mc=10, tol_rank=1e-9, nograph, normalize_jacobians=0);
@#endif
@#if CASE == 4
identification(prior_mc=10, tol_rank=1e-9, nograph);
@#endif
@#if CASE == 5
identification(prior_mc=10, tol_rank=1e-9, nograph);
@#endif
@#if CASE == 6
identification(prior_mc=12, tol_rank=1e-9, nograph);
@#endif
verbatim;
fprintf('CHECK CASE @{CASE}: the command ended\n');
end;
```

Output (the prefix `CHECK` of each line is left out):

```
== monte_carlo -DCASE=0
CASE 0: the command ended
== monte_carlo -DCASE=1
ERROR: Unrecognized field name "si_dREDUCEDFORM".
  in run line 570
  in driver line 245
  in dynare line 300
== monte_carlo -DCASE=2
ERROR: Unrecognized field name "cond".
  in run line 660
  in driver line 244
  in dynare line 300
== monte_carlo -DCASE=3
ERROR: Unrecognized function or variable 'ind_dMINIMAL'.
  in analysis line 509
  in run line 566
  in driver line 244
== monte_carlo -DCASE=4
ERROR: Index exceeds the number of array elements. Index must not exceed 3.
  in analysis line 256
  in run line 566
  in driver line 242
== monte_carlo -DCASE=5
ERROR: Input matrix must not contain NaN or Inf values.
  in rank line 17
  in checks line 91
  in analysis line 546
== monte_carlo -DCASE=6
ERROR: Unable to perform assignment because the size of the left side is 14-by-9 and the size of the right side is 9-by-8.
  in run line 707
  in driver line 243
  in dynare line 300
```

## Analysis
In `matlab/+identification/`:

- **Case 1**: `run.m`, line 570, sizes the storage with `ide_reducedform.si_dREDUCEDFORM`, also when there is no reduced form.
- **Case 2**: `run.m`, lines 550-552: `options_MC = options_ident` comes *before* `options_ident.checks_via_subsets = 0`, so the draws still have the option, and `checks_via_subsets` returns no `cond`.
- **Case 3**: `analysis.m`, lines 501-509: `ind_dMINIMAL` is computed for a draw only if `normalize_jacobians` is set, but read in any case.
- **Case 4**: `analysis.m`, lines 200-210: at the point the number of lags is raised in a local copy; the draws have the original number and the persistent index `ind_dMOMENTS` of the longer vector.
- **Case 5**: `analysis.m`, lines 433-470 and 546: the rows are those that are not zero at the point. At a draw where one of them is zero it is divided by its largest element, 0, and `rank` stops at the `NaN`.
- **Case 6**: `run.m`, lines 637 and 707: the storage has the size of the first draw.

## Suggested fix
None tested as a patch. For case 2 it is enough to exchange the two lines of `run.m`. For case 5, `norm(norm==0) = 1` before the division.
