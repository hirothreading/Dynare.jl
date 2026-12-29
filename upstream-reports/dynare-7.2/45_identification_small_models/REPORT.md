# `identification` fails on small models, with `load_ident_files`, with `order=2` for a linear model, and `checks_via_subsets` reports every parameter as not identified in the spectrum

## Summary
- With `checks_via_subsets=1` and the default `tol_rank`, as soon as one parameter is not identified *all* parameters are listed as not identified by the spectrum (case 4). This one is a wrong result without a message.
- `identification` stops with an indexing error for a model with one endogenous variable (case 1), a model without lags and leads (case 2), and `checks_via_subsets=1` with one parameter (case 3).
- `load_ident_files=1` can't work: the file lacks what it reads back (case 6).
- `order=2` stops for a linear model (case 7), where `stoch_simul` goes on at order 1 with a message.

All but case 2 are in the bug list of pydynare, a Python port of Dynare (`DYNARE_BUGS.md` in github.com/harry-jackson/pydynare, entries 111, 868, 112, 410 and 979), found there under Octave and confirmed here with MATLAB.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare small_models -DCASE=0` to `-DCASE=7`:

```
// identification on small models.
//   CASE=1: one endogenous variable;  CASE=2: no lags and leads;  CASE=3: checks_via_subsets with one parameter;  CASE=4: checks_via_subsets with the default tol_rank in a
//   model where one of the three parameters (b, which enters nowhere) is not identified;  CASE=5: the same with tol_rank=1e-10;  CASE=6: load_ident_files;
//   CASE=7: a linear model with order=2;  CASE=0: runs.
@#ifndef CASE
@#define CASE = 0
@#endif
@#if CASE == 1
var y;
@#else
var y c;
@#endif
varobs y;
varexo e;
parameters rho a b;
rho = 0.8; a = 0.5; b = 0.3;
@#if CASE == 1
model;
y = rho*y(-1) + e;
end;
@#elseif CASE == 2
model;
y = rho*e;
c = a*y;
end;
@#elseif CASE == 7
model(linear);
y = rho*y(-1) + e;
c = a*c(+1) + y;
end;
@#else
model;
y = rho*y(-1) + a*c(-1) + e;
c = 0.5*c(-1) + e;
end;
@#endif
shocks;
var e; stderr 1;
end;
steady;
estimated_params;
rho, 0.8, normal_pdf, 0.8, 0.1;
@#if CASE == 4 || CASE == 5 || CASE == 0
a, 0.5, normal_pdf, 0.5, 0.1;
b, 0.3, normal_pdf, 0.3, 0.1;
@#endif
end;
@#if CASE == 0 || CASE == 1 || CASE == 2
identification(no_identification_strength, nograph);
@#elseif CASE == 3 || CASE == 4
identification(no_identification_strength, nograph, checks_via_subsets=1);
@#elseif CASE == 5
identification(no_identification_strength, nograph, checks_via_subsets=1, tol_rank=1e-10);
@#elseif CASE == 6
identification(no_identification_strength, nograph);
identification(no_identification_strength, nograph, load_ident_files=1);
@#elseif CASE == 7
identification(order=2, no_identification_strength, nograph);
@#endif
verbatim;
fprintf('CHECK CASE @{CASE}: the command ended\n');
@#if CASE == 4 || CASE == 5
r = load([M_.dname '/identification/' M_.fname '_identif.mat']);
names = {'rho', 'a', 'b'};
fprintf('CHECK   single parameters not identified, by the moments: %s; by the spectrum: %s\n', ...
        strjoin(names(r.ide_moments_point.problpars{1}), ' '), strjoin(names(r.ide_spectrum_point.problpars{1}), ' '));
@#endif
end;
```

Output (the prefix `CHECK` of each line is left out):

```
== small_models -DCASE=0
CASE 0: the command ended
== small_models -DCASE=1
ERROR: Dimensions of arrays being concatenated are not consistent.
  in legacy_dynamic_g1 line 29
  in get_perturbation_params_derivs line 546
  in get_jacobians line 155
== small_models -DCASE=2
ERROR: Index in position 1 exceeds array bounds. Index must not exceed 1.
  in get_perturbation_params_derivs line 216
  in get_jacobians line 155
  in analysis line 144
== small_models -DCASE=3
ERROR: Index exceeds array bounds.
  in checks_via_subsets line 483
  in analysis line 538
  in run line 489
== small_models -DCASE=4
CASE 4: the command ended
  single parameters not identified, by the moments: b; by the spectrum: rho a b
== small_models -DCASE=5
CASE 5: the command ended
  single parameters not identified, by the moments: b; by the spectrum: b
== small_models -DCASE=6
ERROR: Unrecognized function or variable 'pdraws'.
  in run line 865
  in driver line 227
  in dynare line 300
== small_models -DCASE=7
ERROR: Unrecognized field name "ghxx".
  in get_perturbation_params_derivs line 168
  in get_jacobians line 155
  in analysis line 144
```

## Analysis
- **Case 4**: `matlab/+identification/checks_via_subsets.m`, line 254: `if abs(dSPECTRUM(j,j)) < tol_rank`. With `tol_rank='robust'` the number is compared with the codes of the characters, 98 and more. The other criteria test `strcmp(tol_rank,'robust')` first.
- **Case 1**: `legacy_dynamic_g1.m`, line 24: `idx = find(M_.lead_lag_incidence')';`. With one variable `M_.lead_lag_incidence'` is a row, `find` returns a row and `idx` is a column.
- **Case 2**: `get_perturbation_params_derivs.m`, lines 213-227, treats a `lead_lag_incidence` with fewer than three rows as that of a purely backward or forward model; a static one has a single row.
- **Case 3**: `checks_via_subsets.m`, line 483, reads the first set of a list that is empty.
- **Case 6**: `run.m`, line 865, uses `pdraws`, which is saved only with a Monte Carlo sample.
- **Case 7**: `get_perturbation_params_derivs.m`, line 168, reads `dr.ghxx`, which was not computed.

## Proposed fix
For cases 1 and 4.

```diff
--- a/matlab/+identification/legacy_dynamic_g1.m
+++ b/matlab/+identification/legacy_dynamic_g1.m
@@ -21,7 +21,7 @@
 % You should have received a copy of the GNU General Public License
 % along with Dynare.  If not, see <https://www.gnu.org/licenses/>.
 
-idx = find(M_.lead_lag_incidence')';
+idx = reshape(find(M_.lead_lag_incidence'), 1, []); % a row, also with one endogenous variable
 if M_.maximum_lag == 0
     idx = M_.endo_nbr + idx;
 end
--- a/matlab/+identification/checks_via_subsets.m
+++ b/matlab/+identification/checks_via_subsets.m
@@ -251,7 +251,7 @@
     end
     if ~no_identification_spectrum && ~error_indicator.identification_spectrum
         % Diagonal values correspond to single parameters, absolute value needs to be greater than tolerance level
-        if abs(dSPECTRUM(j,j)) < tol_rank
+        if (strcmp(tol_rank,'robust') && dSPECTRUM(j,j) == 0) || (~strcmp(tol_rank,'robust') && abs(dSPECTRUM(j,j)) < tol_rank)
             spectrum_problpars{1} = [spectrum_problpars{1};j];
         end
     end
```

With the patch:

```
== small_models -DCASE=1
CASE 1: the command ended
== small_models -DCASE=4
CASE 4: the command ended
  single parameters not identified, by the moments: b; by the spectrum: b
```
