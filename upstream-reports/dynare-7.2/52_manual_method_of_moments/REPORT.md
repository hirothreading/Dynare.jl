# Manual, `method_of_moments`: results that are described otherwise than they are stored, and an option that the preprocessor rejects

## Summary
1. `oo_.mom.model_moments_params_derivs` is documented as the Jacobian of the moments with `analytic_standard_errors`. It is always empty.
2. `oo_.mom.irf_model_varobs`: "number of observables by number of shocks by maximum horizon". It is horizon x observables x shocks.
3. `M_.matched_irfs_weights`: the manual gives the columns variable, shock, horizon, variable, shock, horizon, weight. They are variable, horizon, shock, variable, horizon, shock, weight.
4. `use_pct` is described among the options, but `method_of_moments(..., use_pct)` is a syntax error (`unexpected USE_PCT`).
5. `irf_matching_file` refers to "`NK_irf_matching_file.m` in the examples directory", which is not there.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare manual_moments` and `dynare manual_moments -DIRF=1`:

```
// The fields of oo_.mom and M_ that the manual describes. IRF=1: impulse response matching; IRF=0: GMM.
@#ifndef IRF
@#define IRF = 0
@#endif
var y c z;
varobs y c z;
varexo e u;
parameters rho a;
rho = 0.8; a = 0.5;
model(linear);
y = rho*y(-1) + e;
c = a*y + 0.3*c(-1) + u;
z = c + y;
end;
shocks;
var e; stderr 1;
var u; stderr 2;
end;
verbatim;
t = (1:60)';
y = sin(t) + 0.3*cos(2.1*t); c = cos(1.7*t) + 0.5*sin(t);
writetable(table(y, c, y+c, 'VariableNames', {'y', 'c', 'z'}), 'data2.csv');
end;
estimated_params;
rho, 0.8, 0, 0.99;
end;
@#if IRF
matched_irfs;
var c; varexo e; periods 1:5; values 0.5;
var y; varexo e; periods 1:5; values 0.9;
end;
matched_irfs_weights;
c(1), e, y(2), e, 0.1;
end;
method_of_moments(mom_method=irf_matching, mode_compute=0, cova_compute=0, nograph);
verbatim;
fprintf('CHECK irf_model_varobs: %s, with 3 observed variables, 2 shocks and a largest horizon of 5\n', mat2str(size(oo_.mom.irf_model_varobs)));
fprintf('CHECK M_.matched_irfs_weights for "c(1), e, y(2), e, 0.1":');
for k = 1:numel(M_.matched_irfs_weights), x = M_.matched_irfs_weights{k}; if isnumeric(x), x = num2str(x); end, fprintf(' {%s}', x); end
fprintf('\n');
end;
@#else
matched_moments;
y*y; c*c; y*c(-1);
end;
method_of_moments(mom_method=GMM, datafile='data2.csv', mode_compute=4, silent_optimizer, verbose, nograph, analytic_standard_errors);
verbatim;
fprintf('CHECK size of oo_.mom.model_moments_params_derivs with analytic_standard_errors: %s\n', mat2str(size(oo_.mom.model_moments_params_derivs)));
fprintf('CHECK fields of oo_.mom.verbose: %s\n', strjoin(fieldnames(oo_.mom.verbose)', ', '));
end;
@#endif
```

Output (the prefix `CHECK` of each line is left out):

```
== manual_moments
size of oo_.mom.model_moments_params_derivs with analytic_standard_errors: [0 0]
fields of oo_.mom.verbose: gmm_stage_1_iter_1, gmm_stage_2_iter_1
== manual_moments -DIRF=1
irf_model_varobs: [5 3 2], with 3 observed variables, 2 shocks and a largest horizon of 5
M_.matched_irfs_weights for "c(1), e, y(2), e, 0.1": {c} {1} {e} {y} {2} {e} {0.1}
```

## Analysis
The first is an oversight in the code: `matlab/+mom/run.m`, line 806, calls the objective function a last time to store the results, with `options_mom_.mom.compute_derivs` false, and so replaces the Jacobian by an empty matrix. The 2nd and 3rd follow from `objective_function.m` (line 314) and from what the preprocessor writes. The examples directory has `examples/estimation/rbc_irf_matching_transformations.m`.

## Suggested fix
For the first, keep the Jacobian of the last evaluation with derivatives; for the others, the manual.
