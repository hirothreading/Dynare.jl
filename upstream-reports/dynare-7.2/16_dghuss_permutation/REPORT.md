# Derivatives of the third-order decision rule: `dghuss` is wrong with two or more shocks

## Summary
`identification.get_perturbation_params_derivs` gives wrong derivatives of `ghuss` with respect to the parameters in its analytic modes (0 and -2) at order 3, as soon as the model has two shocks. The function's own finite differences (mode -1) show it. `dghuss` is used by `identification(order=3)` and by the analytic standard errors of GMM at order 3.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare dghuss`. A model with two correlated shocks; every derivative of mode 0 is compared with that of mode -1. (The `identification` command at the end is there so that the preprocessor writes the derivatives of the model with respect to the parameters.)

```
// The derivative of the decision rule's ghuss with respect to the parameters: analytic (analytic_derivation_mode = 0) against
// Dynare's own finite differences (analytic_derivation_mode = -1). Two correlated shocks.
var y x z;
varobs y x;
varexo e u;
parameters rho a b;
rho = 0.7; a = 0.4; b = 0.3;
model;
x = rho*x(-1) + e;
z = 0.5*z(-1) + u;
exp(y) = a*exp(y(+1)*z(+1) + b*x(+1)^2 + x(+1)*z(+1)) + 1 - a + x*z;
end;
shocks;
var e; stderr 0.2;
var u; stderr 0.3;
corr e, u = 0.3;
end;
steady_state_model;
x = 0; z = 0; y = 0;
end;
steady;
stoch_simul(order=3, periods=0, irf=0, nomoments, noprint);

verbatim;
o = options_; o.qz_criterium = 1+1e-6; o.order = 3; o.k_order_solver = true;
% estim_params_ of an estimated_params block with the three parameters
ep = struct('var_exo', [], 'var_endo', [], 'corrx', [], 'corrn', [], 'param_vals', (1:3)', 'skew_exo', [], ...
            'nvx', 0, 'nvn', 0, 'ncx', 0, 'ncn', 0, 'nsx', 0, 'nendoinit', 0, 'np', 3);
ep = check_for_calibrated_covariances(ep, M_, []);
for mode = [0 -1]
    o.analytic_derivation_mode = mode;
    d.(sprintf('m%d', -mode)) = identification.get_perturbation_params_derivs(M_, o, ep, oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state, 1:3, [], [], false);
end
for q = {'dghx', 'dghu', 'dghxx', 'dghxu', 'dghuu', 'dghs2', 'dghxxx', 'dghxxu', 'dghxuu', 'dghuuu', 'dghxss', 'dghuss'}
    x0 = d.m0.(q{1}); x1 = d.m1.(q{1});
    fprintf('CHECK %-6s: largest difference %.1e, largest element %.1e\n', q{1}, max(abs(x0(:)-x1(:))), max(abs(x1(:))));
end
row = find(strcmp(M_.endo_names(oo_.dr.order_var), 'y'));
for j = 1:3
    fprintf('CHECK derivative of ghuss of y with respect to %-3s: analytic %s, finite differences %s\n', M_.param_names{j}, mat2str(d.m0.dghuss(row, :, j), 6), mat2str(d.m1.dghuss(row, :, j), 6));
end
end;

identification(order=3, no_identification_strength, nograph);
```

Output (the prefix `CHECK` of each line is left out):

```
== dghuss
dghx  : largest difference 0.0e+00, largest element 1.0e+00
dghu  : largest difference 0.0e+00, largest element 0.0e+00
dghxx : largest difference 6.7e-11, largest element 6.4e-01
dghxu : largest difference 2.4e-11, largest element 1.3e+00
dghuu : largest difference 6.9e-12, largest element 3.9e-01
dghs2 : largest difference 1.2e-13, largest element 6.0e-02
dghxxx: largest difference 1.6e-11, largest element 8.5e-02
dghxxu: largest difference 3.3e-11, largest element 1.7e-01
dghxuu: largest difference 2.3e-11, largest element 3.4e-01
dghuuu: largest difference 1.3e-11, largest element 4.5e-01
dghxss: largest difference 2.6e-12, largest element 1.3e-01
dghuss: largest difference 4.2e-02, largest element 1.7e-01
derivative of ghuss of y with respect to rho: analytic [0.0547603 0.014064], finite differences [0.0972403 0.005568]
derivative of ghuss of y with respect to a  : analytic [0.144167 0.079392], finite differences [0.167207 0.074784]
derivative of ghuss of y with respect to b  : analytic [0.00395136 0.009536], finite differences [0.00395136 0.009536]
```

## Analysis
`matlab/+identification/get_perturbation_params_derivs.m`, line 994:

```matlab
    P_xu_u = I_xuu(:,ipermute(id_uux,[1,2,3,4])) + I_xuu(:,ipermute(id_uux,[1,3,2,4]));   % line 992
    P_uu_u = I_uuu(:,ipermute(id_uuu,[1,2,3,4])) + I_uuu(:,ipermute(id_uuu,[1,3,4,2]));   % line 994
```

`P_uu_u` multiplies `kron(zuup, zup)` and must add the column where the two future shocks are exchanged, as `P_xu_u` does for the states. That is the permutation `[1,3,2,4]`; `[1,3,4,2]` is a cyclic one, which also moves the current shock. With a single shock the two are the same. All the other derivatives agree with the finite differences.

## Proposed fix
```diff
--- a/matlab/+identification/get_perturbation_params_derivs.m
+++ b/matlab/+identification/get_perturbation_params_derivs.m
@@ -991,7 +991,7 @@
     P_x_xu = I_xxu(:,ipermute(id_uxx,[1,2,3,4])) + I_xxu(:,ipermute(id_uxx,[1,2,4,3]));
     P_xu_u = I_xuu(:,ipermute(id_uux,[1,2,3,4])) + I_xuu(:,ipermute(id_uux,[1,3,2,4]));
     P_u_uu = I_uuu(:,ipermute(id_uuu,[1,3,4,2])) + I_uuu(:,ipermute(id_uuu,[1,2,4,3])) + I_uuu(:,ipermute(id_uuu,[1,2,3,4]));
-    P_uu_u = I_uuu(:,ipermute(id_uuu,[1,2,3,4])) + I_uuu(:,ipermute(id_uuu,[1,3,4,2]));
+    P_uu_u = I_uuu(:,ipermute(id_uuu,[1,2,3,4])) + I_uuu(:,ipermute(id_uuu,[1,3,2,4]));
 
     zxx = [spalloc(nspred,nspred^2,0);
            ghxx(kcurr~=0,:);
```

With the patch:

```
== dghuss
dghx  : largest difference 0.0e+00, largest element 1.0e+00
dghu  : largest difference 0.0e+00, largest element 0.0e+00
dghxx : largest difference 6.7e-11, largest element 6.4e-01
dghxu : largest difference 2.4e-11, largest element 1.3e+00
dghuu : largest difference 6.9e-12, largest element 3.9e-01
dghs2 : largest difference 1.2e-13, largest element 6.0e-02
dghxxx: largest difference 1.6e-11, largest element 8.5e-02
dghxxu: largest difference 3.3e-11, largest element 1.7e-01
dghxuu: largest difference 2.3e-11, largest element 3.4e-01
dghuuu: largest difference 1.3e-11, largest element 4.5e-01
dghxss: largest difference 2.6e-12, largest element 1.3e-01
dghuss: largest difference 2.2e-13, largest element 1.7e-01
derivative of ghuss of y with respect to rho: analytic [0.0972403 0.005568], finite differences [0.0972403 0.005568]
derivative of ghuss of y with respect to a  : analytic [0.167207 0.074784], finite differences [0.167207 0.074784]
derivative of ghuss of y with respect to b  : analytic [0.00395136 0.009536], finite differences [0.00395136 0.009536]
```
