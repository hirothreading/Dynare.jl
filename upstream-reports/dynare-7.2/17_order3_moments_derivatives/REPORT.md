# Derivatives of the moments at order 3 are wrong, and identification says that all parameters are identified when they are not

## Summary
Two errors in the derivatives of the pruned state space at order 3 (`pruned_state_space_system.m` with `compute_derivs`): a term is left out for the last standard error or correlation, and the derivative of the autocovariances uses the variance of the wrong lag. In Brock and Mirman's model, where the standard error of the shock and the parameter `sigA` enter as a product only, `identification(order=3)` then finds rank 5 for the Jacobian of the moments; the right rank is 4.

These faults are entry 879 of the bug list of pydynare, a Python port of Dynare (`DYNARE_BUGS.md` in github.com/harry-jackson/pydynare), found there under Octave. They are confirmed here with MATLAB.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare moments3`. The Jacobian of the moments in mode 0 is compared with that of Dynare's own finite differences (`analytic_derivation_mode=-1`).

```
// The Jacobian of the theoretical moments at order 3 (pruned state space): analytic (analytic_derivation_mode = 0) against
// Dynare's own finite differences (analytic_derivation_mode = -1), and the rank that identification finds.
// The standard error of the shock and sigA enter the model as a product only: 5 parameters, rank 4. Brock and Mirman's model.
var C K A;
varobs C;
varexo e;
parameters alph betta rhoA sigA;
alph = 0.35; betta = 0.99; rhoA = 0.9; sigA = 0.6;
model;
C^(-1) = alph*betta*C(+1)^(-1)*A(+1)*K^(alph-1);
K = A*K(-1)^alph - C;
log(A) = rhoA*log(A(-1)) + sigA*e;
end;
shocks;
var e = 1;
end;
steady_state_model;
A = 1;
K = (alph*betta)^(1/(1-alph));
C = K^alph - K;
end;
steady;
identification(order=3, ar=3, tol_rank=1e-6, tol_deriv=1e-5, analytic_derivation_mode=0, no_identification_strength, no_identification_spectrum, nograph);
verbatim;
file = [M_.dname '/identification/' M_.fname '_identif.mat'];
analytic = load(file);
end;
identification(order=3, ar=3, tol_rank=1e-6, tol_deriv=1e-5, analytic_derivation_mode=-1, no_identification_strength, no_identification_spectrum, nograph);
verbatim;
numerical = load(file);
m0 = analytic.ide_moments_point; m1 = numerical.ide_moments_point;
names = {'stderr e', 'alph', 'betta', 'rhoA', 'sigA'};
for j = 1:5
    fprintf('CHECK %-8s: largest difference of the column of dMOMENTS %.1e, largest element %.1e\n', names{j}, max(abs(m0.dMOMENTS(:,j)-m1.dMOMENTS(:,j))), max(abs(m1.dMOMENTS(:,j))));
end
fprintf('CHECK rank of the Jacobian of the moments: analytic %d, finite differences %d (of 5 parameters)\n', m0.rank, m1.rank);
end;
```

Output (the prefix `CHECK` of each line is left out):

```
== moments3
stderr e: largest difference of the column of dMOMENTS 7.7e-01, largest element 3.9e+01
alph    : largest difference of the column of dMOMENTS 1.1e+00, largest element 1.5e+01
betta   : largest difference of the column of dMOMENTS 3.0e-01, largest element 1.4e-01
rhoA    : largest difference of the column of dMOMENTS 3.7e+00, largest element 2.0e+02
sigA    : largest difference of the column of dMOMENTS 4.4e-08, largest element 6.6e+01
rank of the Jacobian of the moments: analytic 5, finite differences 4 (of 5 parameters)
```

## Analysis
`matlab/+pruned_SS/pruned_state_space_system.m`:

1. Line 647, in the loop over all the parameters for the derivatives of `E[xrd*xf']`:

```matlab
                if jp2 < (stderrparam_nbr+corrparam_nbr)
                    dE_u_u_u_u_jp2 = QPu*dE_u_u_u_u(:,jp2);
                else
                    dE_u_u_u_u_jp2 = zeros(u_nbr^4,1);
```

The standard errors and correlations are the parameters `1` to `stderrparam_nbr+corrparam_nbr`, so the last of them gets zeros. The same test on line 522 has `<=`.

2. Lines 1132-1133, in the recursion over the lags:

```matlab
                Var_zi       = A*Var_zi + B*E_inovzlagi;
                dVar_zi_jpVi = dA(:,:,jpVi)*Var_zi + A*dVar_zi_jpVi + dB(:,:,jpVi)*E_inovzlagi + + B*dE_inovzlagi_jpVi;
```

The second line is the derivative of the first, in which `dA` multiplies the *old* `Var_zi`; it has already been replaced by the new one.

## Proposed fix
```diff
--- a/matlab/+pruned_SS/pruned_state_space_system.m
+++ b/matlab/+pruned_SS/pruned_state_space_system.m
@@ -644,7 +644,7 @@
             dE_xf_xfxf_xf = zeros(x_nbr^2,x_nbr^2,totparam_nbr);
             dE_xrdxf      = zeros(x_nbr,x_nbr,totparam_nbr);
             for jp2 = 1:totparam_nbr
-                if jp2 < (stderrparam_nbr+corrparam_nbr)
+                if jp2 <= (stderrparam_nbr+corrparam_nbr)
                     dE_u_u_u_u_jp2 = QPu*dE_u_u_u_u(:,jp2);
                 else
                     dE_u_u_u_u_jp2 = zeros(u_nbr^4,1);
@@ -1129,8 +1129,8 @@
             if order <= 2
                 dVar_yi(stationary_vars,stationary_vars,i,jpVi) = dC(stationary_vars,:,jpVi)*Ai*tmp + C(stationary_vars,:)*dAi_jpVi*tmp + C(stationary_vars,:)*Ai*dtmp_jpVi;
             else
-                Var_zi       = A*Var_zi + B*E_inovzlagi;
                 dVar_zi_jpVi = dA(:,:,jpVi)*Var_zi + A*dVar_zi_jpVi + dB(:,:,jpVi)*E_inovzlagi + + B*dE_inovzlagi_jpVi;
+                Var_zi       = A*Var_zi + B*E_inovzlagi;
                 dhxi_jpVi = dhx(:,:,jpVi)*hxi + hx*dhxi_jpVi;
                 hxi = hx*hxi;
                 E_inovzlagi = zeros(inov_nbr,z_nbr);
```

With the patch:

```
== moments3
stderr e: largest difference of the column of dMOMENTS 9.3e-09, largest element 3.9e+01
alph    : largest difference of the column of dMOMENTS 6.8e-09, largest element 1.5e+01
betta   : largest difference of the column of dMOMENTS 1.4e-09, largest element 1.4e-01
rhoA    : largest difference of the column of dMOMENTS 5.8e-06, largest element 2.0e+02
sigA    : largest difference of the column of dMOMENTS 4.4e-08, largest element 6.6e+01
rank of the Jacobian of the moments: analytic 4, finite differences 4 (of 5 parameters)
```
