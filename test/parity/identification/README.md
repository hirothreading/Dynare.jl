# The command `identification` at order 1, at one point

`src/identification/` against MATLAB Dynare 7.2 (stock files): `+identification/run.m`, `analysis.m`, `get_jacobians.m`, `get_minimal_state_representation.m`,
`numerical_objective.m`, `checks.m`, `checks_via_subsets.m`, `bruteforce.m`, `display.m`, and `+pruned_SS/pruned_state_space_system.m` at order 1.

| File | What it is |
|---|---|
| `cases.txt` | the cases: model, macro variables, options of the command |
| `*.mod` | the models of Dynare's test suite (`SOURCE.md`), Smets and Wouters (`sw2007.mod`) and the NKM without its constraint (`nkm.mod`), up to the first command |
| `make_fixtures.m`, `ident_store.m`, `ident_clean.m`, `fixed_minimal.m` | write `fixtures.csv`, `margins.csv`, `reports.txt` |
| `make_noise.m`, `nudge_point.m` | write `noise.csv`: how far MATLAB's own results move (`../measured_noise.jl`) |
| `make_behaviour.m` | writes `matlab_behaviour.txt`: where MATLAB fails or is doubtful |
| `run_matlab.sh [script]` | runs one of the three scripts (M4 Mac mini, MATLAB R2026a: about 2, 6 and 1 minutes); `make_noise` needs the committed `fixtures.csv` |
| `test_identification.jl` | the test |

The commands of a model run one after the other in one `.mod` file, in MATLAB and in Julia. MATLAB's results are those that `run.m` saves in
`<model>/identification/<model>_identif.mat`, and the text that it prints.

## What is compared

- **The Jacobians** `dMOMENTS`, `dSPECTRUM`, `dSPECTRUM_NO_MEAN`, `tilda_dSPECTRUM`, `dMINIMAL`, `dREDUCEDFORM`, `dDYNAMIC`: every element at 1e-9 times the largest element of its
  column (the parameter); for a column of zeros at 1e-9. The vectors `MOMENTS`, `REDUCEDFORM`, `DYNAMIC` and the collinearity coefficients `Mco`, `Pco`, `cosndMOMENTS`: at 1e-9 times the
  largest element (of the column for `Pco`).
- **Exactly**: the ranks, the indices of the rows that are not zero, `ind0`, `ino`, `indno`, `jweak`, `jweak_pair`, `problpars`, `pars`, `minimal_state_space`, and the
  whole text of the report. With two or more singular vectors in the null space their basis depends on the LAPACK library, and so do the rows of `indno`:
  then their number and the parameters in any of them are compared.
- **Condition numbers**: 1e-6 relative, or an error of 1e-13 of the smallest singular value in units of the largest one (the inverse of the condition number): the
  condition number of a singular matrix is made of rounding errors.
- **Singular values** `S`: 1e-6 relative or 1e-13 times the largest; **singular vectors** `V`: up to their sign, at 1e-9 plus the error that the distance to the next singular
  value allows for an error of 1e-13 of the matrix; those of the zero singular values as the space that they span, or when some of them are not in `V` (which has the last 4 only) by the product of
  the Jacobian with them.
- **The minimal system.** MATLAB doesn't fix the basis of its states when it has fewer states than the solution: it comes from singular value decompositions. Then
  the singular values of `dMINIMAL` and of its columns of the parameters, which don't depend on an orthogonal basis, are compared instead of the elements, and the ranks and
  sets; not `Mco`, `Pco` and `cond`, which with `normalize_jacobians` depend on the basis. See the next section for the reference.

## Listed as ill conditioned

By their cause, whatever the gap on this machine:
1. **The modes with finite differences** (`analytic_derivation_mode` -1 and -2, chosen in `cases.txt` or by Dynare itself when the `steady_state_model` block changes parameters or some are `NaN`:
   `kim2`, `nkm_prior_mean`, `sw_prior_mean`, `sw_strength`). The rounding errors of the solution are divided by the distance of the two points, 2e-5.
2. **`Mco` of the spectrum when its matrix is singular**: MATLAB takes it from the inverse of this matrix.

There the values that move in MATLAB, when the parameters are multiplied by `1 ± 1e-13`, by more than a tenth of the plain tolerance have the measured-noise criterion (`noise.csv`); the others keep
the plain one.

Tolerances of ranks: with the default `tol_rank = 'robust'` (about 1e-14) a singular value of a finite difference (1e-11) or the coefficient `Mco` of an exactly collinear parameter (1 to a few
`eps`) can fall on either side. The cases where `margins.csv` showed this (`kron_*`, `kim2_*`, `cgg_no_estimated`, `fwd_varobs_x`) have a `tol_rank` away from the singular values; `margins.csv` has the
singular values on both sides of each rank. `kron_mode_m1` has `tol_deriv = 1e-5`: the default, 1e-8, is within the rounding errors of its finite differences. `kron_prior_mean` is without the spectrum: MATLAB's `Mco` there
is made of rounding errors (0.90 for a parameter that is exactly collinear, which the report then leaves out). The brute-force search of `kim2` stops at groups of one parameter: a group with two collinear parameters
explains with the rounding errors of their difference.

## Where Dynare.jl departs from MATLAB

- **The derivatives of a reduced minimal system** (pydynare's `DYNARE_BUGS.md` #729, confirmed here). When some states of the solution are not controllable or not observable,
  `get_minimal_state_representation.m` keeps the last states of the staircase but takes the derivatives of the *first* ones, the uncontrollable ones. Smets and Wouters at the prior mean: MATLAB says that the
  minimal system identifies all the parameters, while the moments and the spectrum find the two collinear pairs `[cmap, crhopinf]` and `[cmaw, crhow]` that the header of the original `.mod` file documents. With the
  derivatives of the right states the three criteria agree. The same in `cgg`, whose title in Dynare's test suite says that the criteria differ "due to numerical errors", in `as2007_kronflags` and in
  `as2007` without `estimated_params`. Dynare.jl gives the right ones; the reference is MATLAB with a copy of the file in which three lines are changed (`fixed_minimal.m`; criterion `minimal_fixed` and
  reports `:fixed`). The ranks and sets of the stock file are in the fixtures too (criterion `minimal`).
- **`checks_via_subsets` with the default `tol_rank`** (#111, confirmed): MATLAB compares the diagonal of the spectrum's matrix with the characters of `'robust'`, and reports every parameter as not identified
  when the rank is deficient. Dynare.jl uses the tolerance of the rank.
- **`Mco` and `jweak` of the spectrum where its matrix is singular** come from the eigenvalues, not from `inv` of a singular matrix (`gram_multicollinearity`).
- **The strength analysis** (since 2026-12-28, `../identification_strength`, where the strengths, the Monte Carlo sample and the figures are compared). It also takes out of the reduced form and of the
  dynamic model the rows that depend only on parameters which its information matrix doesn't identify (`kron_strength`: `cond`, `Mco`, `Pco` and the rows differ from `kron_mode_0`). In the `*_strength` cases here every
  field of the two criteria is compared but the vectors `REDUCEDFORM` and `DYNAMIC`, from which MATLAB doesn't take the rows out. The commands of this test run with `nograph`, and the lines of the reports
  about the simulated moments are left out on both sides (the two sides simulate other samples).
- **MATLAB fails, Dynare.jl doesn't**: `checks_via_subsets` with one parameter (#112) or when the moments are left out (`display.m`: no field `si_dMOMENTS`); models of one endogenous variable (#868).
- **No solution at the point**: MATLAB draws up to 50 points from the prior; Dynare.jl stops with MATLAB's message.
- `load_ident_files` fails in MATLAB (#410): an error here.
