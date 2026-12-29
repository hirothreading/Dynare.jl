# `identification(order=3)`: the Jacobian of the dynamic model ignores the third derivatives, and that of the spectrum is wrong for the shocks

## Summary
Three errors in `get_jacobians.m` at order 3: the Jacobian of the dynamic model contains the derivatives of the second derivatives twice and those of the third derivatives never; the vector `DYNAMIC` beside it lacks the symmetric elements; and the spectrum is differentiated with respect to the standard errors and correlations of the shocks as if only the covariance matrix of the innovations depended on them. A parameter that enters only the third derivatives is reported as not identified in the model.

The first one is entry 880 of the bug list of pydynare (`DYNARE_BUGS.md` in github.com/harry-jackson/pydynare), found there under Octave and confirmed here with MATLAB.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare jacobians3`. `b` and `c` enter the third derivatives of the model only. The Gram matrix `G` of the spectrum is compared with that of Dynare's own finite differences.

```
// Three Jacobians of identification at order 3. The parameter c enters the third derivatives of the model only.
// y has a decision rule that depends on the variance of the shocks: x(+1)^2 has the mean rho^2*x^2 + var(e).
var y x z;
varobs y x;
varexo e u;
parameters rho a b c;
rho = 0.7; a = 0.4; b = 0.3; c = 0.5;
model;
x = rho*x(-1) + e;
z = 0.5*z(-1) + u;
y = a*y(+1) + x + z + b*x*x(+1)^2 + c*x^2*z;
end;
shocks;
var e; stderr 0.8;
var u; stderr 0.5;
end;
steady_state_model;
x = 0; z = 0; y = 0;
end;
steady;
identification(order=3, analytic_derivation_mode=0, no_identification_strength, no_identification_moments, grid_nbr=20, nograph);
verbatim;
file = [M_.dname '/identification/' M_.fname '_identif.mat'];
analytic = load(file);
end;
identification(order=3, analytic_derivation_mode=-1, no_identification_strength, no_identification_moments, grid_nbr=20, nograph);
verbatim;
numerical = load(file);
names = {'stderr e', 'stderr u', 'rho', 'a', 'b', 'c'};
s0 = analytic.ide_spectrum_point.dSPECTRUM_NO_MEAN; s1 = numerical.ide_spectrum_point.dSPECTRUM_NO_MEAN;
for j = 1:6
    fprintf('CHECK spectrum, G(j,j) for %-8s: analytic %.6f, finite differences %.6f\n', names{j}, s0(j,j), s1(j,j));
end
d = analytic.ide_dynamic_point;
fprintf('CHECK dynamic model: rank of the Jacobian %d of 4 parameters\n', d.rank);
fprintf('CHECK dynamic model: largest derivative with respect to c %g\n', full(max(abs(d.dDYNAMIC(:, 4)))));
fprintf('CHECK dynamic model: nonzero elements of DYNAMIC %d, rows of dDYNAMIC with a derivative %d\n', nnz(d.DYNAMIC), numel(d.ind_dDYNAMIC));
end;
```

Output (the prefix `CHECK` of each line is left out):

```
== jacobians3
spectrum, G(j,j) for stderr e: analytic 292.891040, finite differences 434.417195
spectrum, G(j,j) for stderr u: analytic 8.416485, finite differences 8.416485
spectrum, G(j,j) for rho     : analytic 1535.731029, finite differences 1535.731039
spectrum, G(j,j) for a       : analytic 86.207014, finite differences 86.207014
spectrum, G(j,j) for b       : analytic 108.710101, finite differences 108.710101
spectrum, G(j,j) for c       : analytic 1.830178, finite differences 1.830178
dynamic model: rank of the Jacobian 2 of 4 parameters
dynamic model: largest derivative with respect to c 0
dynamic model: nonzero elements of DYNAMIC 2, rows of dDYNAMIC with a derivative 2
```

## Analysis
`matlab/+identification/get_jacobians.m`:

1. Lines 223-224: the comment of the last line says "reshape dg3", the code stacks `dr.derivs.dg2` again:

```matlab
                reshape(dr.derivs.dg2,size(dr.derivs.dg1,1)*size(dr.derivs.dg1,2)^2,size(dr.derivs.dg1,3));
                reshape(dr.derivs.dg2,size(dr.derivs.dg1,1)*size(dr.derivs.dg1,2)^2,size(dr.derivs.dg1,3))]; %reshape dg3 in DR order
```

2. Line 214: `legacy_dynamic_g3` gives the third derivatives without their symmetric elements, while `dr.derivs.dg3` has them (`get_perturbation_params_derivs.m` calls `unfold_g3`), so that the rows of `DYNAMIC` and `dDYNAMIC` don't correspond.

3. Line 368: `if j <= stderrparam_nbr+corrparam_nbr %stderr and corr parameters: only dSig is nonzero`. That is so at orders 1 and 2. At order 3 the matrices `A`, `B`, `C` and `D` of the pruned state space contain `ghxss` and `ghuss`, which depend on the variances of the shocks.

## Proposed fix
```diff
--- a/matlab/+identification/get_jacobians.m
+++ b/matlab/+identification/get_jacobians.m
@@ -211,7 +211,7 @@
     g3_v = feval([fname,'.dynamic_g3'], yy0, exo_steady_state', params, dr.ys, T, T_order);
     g1 = identification.legacy_dynamic_g1(g1, M_);
     g2 = identification.legacy_dynamic_g2(g2_v, M_);
-    g3 = identification.legacy_dynamic_g3(g3_v, M_);
+    g3 = identification.unfold_g3(identification.legacy_dynamic_g3(g3_v, M_), size(g1, 2)); % with the symmetric elements, as dg3
     %g1 is [endo_nbr by yy0ex0_nbr first derivative (wrt all dynamic variables) of dynamic model equations, i.e. df/dyy0ex0, rows are in declaration order, columns in lead_lag_incidence order
     %g2 is [endo_nbr by yy0ex0_nbr^2] second derivative (wrt all dynamic variables) of dynamic model equations, i.e. d(df/dyy0ex0)/dyy0ex0, rows are in declaration order, columns in lead_lag_incidence order
     DYNAMIC = [Yss;
@@ -221,7 +221,7 @@
     dDYNAMIC = [dr.derivs.dYss;
                 reshape(dr.derivs.dg1,size(dr.derivs.dg1,1)*size(dr.derivs.dg1,2),size(dr.derivs.dg1,3));  %reshape dg1 in DR order
                 reshape(dr.derivs.dg2,size(dr.derivs.dg1,1)*size(dr.derivs.dg1,2)^2,size(dr.derivs.dg1,3));
-                reshape(dr.derivs.dg2,size(dr.derivs.dg1,1)*size(dr.derivs.dg1,2)^2,size(dr.derivs.dg1,3))]; %reshape dg3 in DR order
+                reshape(dr.derivs.dg3,size(dr.derivs.dg1,1)*size(dr.derivs.dg1,2)^3,size(dr.derivs.dg1,3))]; %reshape dg3 in DR order
     REDUCEDFORM = [Yss;
                    vec(dr.ghx);
                    dyn_vech(dr.ghu*Sigma_e*transpose(dr.ghu));
@@ -365,7 +365,7 @@
             Transferfct = pruned.D + pruned.C*invIzminusA*pruned.B;
             dOmega = zeros(obs_nbr^2,totparam_nbr);
             for j = 1:totparam_nbr
-                if j <= stderrparam_nbr+corrparam_nbr %stderr and corr parameters: only dSig is nonzero
+                if order < 3 && j <= stderrparam_nbr+corrparam_nbr %stderr and corr parameters: only dSig is nonzero (at order 3 A, B, C and D depend on them too)
                     dOmega_tmp = Transferfct*pruned.dVarinov(:,:,j)*Transferfct';
                 else %model parameters
                     dinvIzminusA = -invIzminusA*(-pruned.dA(:,:,j))*invIzminusA;
```

With the patch:

```
== jacobians3
spectrum, G(j,j) for stderr e: analytic 434.417194, finite differences 434.417195
spectrum, G(j,j) for stderr u: analytic 8.416485, finite differences 8.416485
spectrum, G(j,j) for rho     : analytic 1535.731029, finite differences 1535.731039
spectrum, G(j,j) for a       : analytic 86.207014, finite differences 86.207014
spectrum, G(j,j) for b       : analytic 108.710101, finite differences 108.710101
spectrum, G(j,j) for c       : analytic 1.830178, finite differences 1.830178
dynamic model: rank of the Jacobian 4 of 4 parameters
dynamic model: largest derivative with respect to c 2
dynamic model: nonzero elements of DYNAMIC 8, rows of dDYNAMIC with a derivative 8
```
