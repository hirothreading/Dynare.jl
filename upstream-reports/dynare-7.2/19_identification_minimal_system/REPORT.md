# Identification by the minimal system (Komunjer and Ng) uses the derivatives of the wrong states when the solution has a redundant state

## Summary
When some states of the solution are not controllable or not observable, `get_minimal_state_representation.m` reduces the system correctly but takes the derivatives of other states, the ones it has removed. The result is wrong without a message: below, a model whose three parameters are identified (it is an ARMA(1,1)) fails the order condition. In larger models it goes the other way: for Smets and Wouters (2007) at the prior mean the minimal system finds all parameters identified, while the moments and the spectrum find two pairs that are not.

This fault is entry 729 of the bug list of pydynare, a Python port of Dynare (`DYNARE_BUGS.md` in github.com/harry-jackson/pydynare), found there under Octave. It is confirmed here with MATLAB.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare minimal`. The last line calls the routine directly: the minimal system has one state, with `A = rho`, so the derivative of `A` with respect to `rho` must be 1.

```
// The minimal system criterion of identification (Komunjer and Ng, 2011) when the solution has a redundant state.
// y = x, so the two states x(-1) and y(-1) move together. The observed variable is an ARMA(1,1), c = rho*c(-1) + e + a*e(-1):
// rho, a and the standard error of e are identified.
var c x y;
varobs c;
varexo e;
parameters rho a;
rho = 0.8; a = 0.3;
model(linear);
x = rho*x(-1) + e;
y = x;
c = x + a*y(-1);
end;
shocks;
var e; stderr 0.5;
end;
steady;
stoch_simul(order=1, periods=0, irf=0, nomoments, noprint);
identification(ar=3, no_identification_strength, nograph);
verbatim;
r = load([M_.dname '/identification/' M_.fname '_identif.mat']);
fprintf('CHECK rank by the moments %d, by the spectrum %d, of 3 parameters\n', r.ide_moments_point.rank, r.ide_spectrum_point.rank);
if isfield(r.ide_minimal_point, 'rank')
    fprintf('CHECK minimal system: rank %d of %d columns\n', r.ide_minimal_point.rank, size(r.ide_minimal_point.dMINIMAL, 2));
else
    fprintf('CHECK minimal system: skipped, "Order condition for dMINIMAL failed"\n');
end
% the matrices of the minimal system, c = C*s(-1) + D*e, s = A*s(-1) + B*e, and their derivatives with respect to rho
dr = oo_.dr; o = options_; o.analytic_derivation_mode = 0;
i = dr.order_var(M_.nstatic+(1:M_.nspred));   % x and y, the states
dr.derivs = identification.get_perturbation_params_derivs(M_, o, estim_params_, dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state, 1:2, 1, [], 0);
s = dr.inv_order_var(i); ic = dr.inv_order_var(1);
S = struct('A', dr.ghx(s,:), 'B', dr.ghu(s,:), 'C', dr.ghx(ic,:), 'D', dr.ghu(ic,:), ...
           'dA', dr.derivs.dghx(s,:,:), 'dB', dr.derivs.dghu(s,:,:), 'dC', dr.derivs.dghx(ic,:,:), 'dD', dr.derivs.dghu(ic,:,:));
[ok, n, m] = identification.get_minimal_state_representation(S, 1);
fprintf('CHECK minimal system with %d state: A = %g, dA/drho = %g (A = rho)\n', n, m.A, m.dA(1,1,2));
end;
```

Output (the prefix `CHECK` of each line is left out):

```
== minimal
rank by the moments 3, by the spectrum 3, of 3 parameters
minimal system: skipped, "Order condition for dMINIMAL failed"
minimal system with 1 state: A = 0.8, dA/drho = -7.85046e-17 (A = rho)
```

## Analysis
`matlab/+identification/get_minimal_state_representation.m`. `minrealold` puts the uncontrollable states first and keeps the *last* ones (lines 217-219):

```matlab
    am = am(nu+1:ns,nu+1:ns);
    bm = bm(nu+1:ns,:);
    cm = cm(:,nu+1:ns);
```

It returns the whole orthogonal matrix `U` of the first staircase. The caller then keeps the *first* `minns` rows and columns of the transformed derivatives (lines 111-116):

```matlab
                    dA_tmp = U*SYS.dA(:,:,jp)*U';
                    ...
                    minSYS.dA(:,:,jp) = dA_tmp(1:minns,1:minns);
```

These belong to the states that were removed. Moreover the matrix of the second staircase (observability) is discarded (`[am,bm,cm,~,k] = ObservabilityStaircaseRosenbrock(...)`), so the derivatives are not in the basis of the reduced system when states are removed there.

## Proposed fix
Cut `U` like the matrices, and combine it with the second staircase. The caller is unchanged:

```diff
--- a/matlab/+identification/get_minimal_state_representation.m
+++ b/matlab/+identification/get_minimal_state_representation.m
@@ -217,15 +217,17 @@
     am = am(nu+1:ns,nu+1:ns);
     bm = bm(nu+1:ns,:);
     cm = cm(:,nu+1:ns);
+    U = U(nu+1:ns,:); % the rows of the controllable states
     ns = ns - nu;
     if ns
-        [am,bm,cm,~,k] = ObservabilityStaircaseRosenbrock(am,bm,cm,tol);
+        [am,bm,cm,U2,k] = ObservabilityStaircaseRosenbrock(am,bm,cm,tol);
         kk = sum(k);
         nu = ns - kk;
         nn = nn + nu;
         am = am(nu+1:ns,nu+1:ns);
         bm = bm(nu+1:ns,:);
         cm = cm(:,nu+1:ns);
+        U = U2(nu+1:ns,:)*U; % the rows of the controllable and observable states
     end
     mSYS.A = am;
     mSYS.B = bm;
```

With the patch:

```
== minimal
rank by the moments 3, by the spectrum 3, of 3 parameters
minimal system: rank 5 of 5 columns
minimal system with 1 state: A = 0.8, dA/drho = 1 (A = rho)
```
