# `analytic_derivation_mode=-1` and `-2`: wrong derivatives when the steady state is computed numerically

## Summary
The modes with finite differences of `identification` (and of `analytic_derivation`) move each parameter by 1e-5 and compute the steady state again. With an `initval` block the solver starts from the old steady state, and if the residuals there are below its tolerance (6e-6) it returns it unchanged. The derivative of the steady state is then 0, and the derivatives of the decision rule, taken at a point that is not the steady state, are wrong too. No message.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare numerical_steady`. The static equation of `y` is `0.1*y^3 = 0.1*a`, so the derivatives are known.

```
// The derivative of the steady state with respect to a parameter when the steady state is computed numerically (initval block), in
// the modes with finite differences of identification. y^3 = a at the steady state, so dy/da = a^(-2/3)/3.
var y x;
varobs y x;
varexo e;
parameters rho a;
rho = 0.8; a = 2;
model;
x = rho*x(-1) + e;
0.1*y^3 = 0.1*a*exp(x);
end;
initval;
x = 0; y = 1.2;
end;
steady;
shocks;
var e; stderr 0.1;
end;
stoch_simul(order=1, periods=0, irf=0, nomoments, noprint);
verbatim;
fprintf('CHECK exact derivative of the steady state of y with respect to a: %.6f\n', 2^(-2/3)/3);
o = options_; o.qz_criterium = 1+1e-6;
iy = oo_.dr.inv_order_var(1);
% estim_params_ of an estimated_params block with the two parameters
ep = struct('var_exo', [], 'var_endo', [], 'corrx', [], 'corrn', [], 'param_vals', (1:2)', 'skew_exo', [], ...
            'nvx', 0, 'nvn', 0, 'ncx', 0, 'ncn', 0, 'nsx', 0, 'nendoinit', 0, 'np', 2);
tolerances = [o.solve_tolf, 1e-13];
for mode = [0 -1 -2]
    for tolf = tolerances
        o.solve_tolf = tolf; o.analytic_derivation_mode = mode;
        d = identification.get_perturbation_params_derivs(M_, o, ep, oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state, 1:2, [], [], false);
        fprintf('CHECK analytic_derivation_mode = %2d, solve_tolf = %.1e: derivative %.6f, derivative of ghx of y with respect to a %.6f\n', mode, tolf, full(d.dYss(iy, 2)), full(d.dghx(iy, 1, 2)));
    end
end
fprintf('CHECK exact derivative of ghx of y with respect to a: %.6f\n', 0.8*2^(-2/3)/9);
end;
identification(no_identification_strength, analytic_derivation_mode=-1, nograph);
```

Output (the prefix `CHECK` of each line is left out):

```
== numerical_steady
exact derivative of the steady state of y with respect to a: 0.209987
analytic_derivation_mode =  0, solve_tolf = 6.1e-06: derivative 0.209984, derivative of ghx of y with respect to a 0.055998
analytic_derivation_mode =  0, solve_tolf = 1.0e-13: derivative 0.209984, derivative of ghx of y with respect to a 0.055998
analytic_derivation_mode = -1, solve_tolf = 6.1e-06: derivative 0.000000, derivative of ghx of y with respect to a 0.167988
analytic_derivation_mode = -1, solve_tolf = 1.0e-13: derivative 0.209987, derivative of ghx of y with respect to a 0.055996
analytic_derivation_mode = -2, solve_tolf = 6.1e-06: derivative 0.000000, derivative of ghx of y with respect to a 0.167988
analytic_derivation_mode = -2, solve_tolf = 1.0e-13: derivative 0.209987, derivative of ghx of y with respect to a 0.055997
exact derivative of ghx of y with respect to a: 0.055996
```

## Analysis
`matlab/+identification/fjaco.m` uses the step `options_.dynatol.x` (1e-5), and `compute_decision_rules` solves for the steady state with `options_.solve_tolf` (`eps^(1/3)`, 6.1e-6). A step of 1e-5 in a parameter changes the residual of an equation by 1e-5 times its derivative with respect to the parameter; for a derivative smaller than about 0.6 the old steady state passes the test. With `solve_tolf = 1e-13` the derivatives are right.

## Suggested fix
Use a tolerance much smaller than the step in the two modes, for example `options_.solve_tolf = min(options_.solve_tolf, eps^(2/3))` before `fjaco` is called. Not tested as a patch; the output shows the effect of the tolerance.
