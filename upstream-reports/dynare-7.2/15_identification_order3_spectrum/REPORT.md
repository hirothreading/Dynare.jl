# Identification at order 3: the spectral density treats correlated innovations as white noise

## Summary
At `order=3` the criterion based on the spectrum (Qu and Tkachenko; Mutschler, 2015) uses a spectral density that is not the one of the model: the integral of the density of a variable is not its variance. The formula is that of a state space with white-noise innovations, but one of the innovations of the pruned state space of order 3 is correlated with the past. Orders 1 and 2 are right. No message.

## Version and platform
Dynare 7.2 (the macOS arm64 package), MATLAB R2026a, macOS on Apple silicon (arm64).

## Reproducer
`dynare spectrum3`. It takes the variance and the spectral density of consumption from Dynare's own `identification.numerical_objective` (outputs 1 and 2) and compares the variance with the integral of the density over [-pi, pi].

```
// The spectral density that identification uses at order 3, against the variance: the integral of a spectral density over
// [-pi, pi] must be the variance. Brock and Mirman's growth model.
var C K A;
varobs C;
varexo e;
parameters alph betta rhoA sigA;
alph = 0.35; betta = 0.99; rhoA = 0.9; sigA = 0.3;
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
stoch_simul(order=3, pruning, periods=0, irf=0, nomoments, noprint);

verbatim;
for order = 1:3
    o = options_; o.options_ident = []; o.order = order; o.k_order_solver = order == 3; o.pruning = true;
    dr = compute_decision_rules(M_, o, oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
    n = 2000;     % points in [-pi, pi]
    density = @(flag) identification.numerical_objective(M_.params, flag, estim_params_, M_, o, 1:M_.param_nbr, [], dr.inv_order_var(1), 0, 0, n, dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
    g = real(density(2));                        % spectral density of C at the n/2+1 frequencies of [0, pi]
    integral = 2*(pi/(n/2))*(sum(g) - (g(1)+g(end))/2);
    fprintf('CHECK order %d: variance of C %.8f, integral of its spectral density %.8f, ratio %.6f\n', order, density(1), integral, integral/density(1));
end
rng(1);
y = simult_(M_, o, dr.ys, dr, randn(2e6, 1), 3);
fprintf('CHECK order 3: variance of C in a simulation of 2000000 periods %.8f\n', var(y(1, 1000:end)));
end;
```

Output (the prefix `CHECK` of each line is left out):

```
== spectrum3
order 1: variance of C 0.14133963, integral of its spectral density 0.14133963, ratio 1.000000
order 2: variance of C 0.21457332, integral of its spectral density 0.21457332, ratio 1.000000
order 3: variance of C 0.42428285, integral of its spectral density 0.33607778, ratio 0.792108
order 3: variance of C in a simulation of 2000000 periods 0.42737188
```

## Analysis
The pruned state space of order 3 has the innovation `kron(xf(-1), kron(u, u))` (`id_inov6_xf_u_u` in `matlab/+pruned_SS/pruned_state_space_system.m`). Given the past its mean is `kron(xf(-1), vec(Sigma_e))`, not zero, so it is correlated with the state `xf(-1)` and with its own past. The function that computes the moments takes this into account (`E_inovzlag1`), and its variance agrees with the simulation above. The two places that compute the spectral density don't:

- `matlab/+identification/numerical_objective.m`, lines 107-108 (`analytic_derivation_mode=-1`);
- `matlab/+identification/get_jacobians.m`, lines 337-388 (the other modes).

Both use `H(w)*Varinov*H(w)'/(2*pi)`, with `H` the transfer function of `A`, `B`, `C`, `D`, which holds for innovations that are white noise and uncorrelated with the past.

## Proposed fix
One way: move the mean `kron(xf(-1), vec(Sigma_e))` from the innovation into the transition (`A`, `C`) and take it out of the innovation's variance. The transformed system has white-noise innovations, and the same formula then applies. `pruned_state_space_system.m` returns it beside the usual one:

```diff
--- a/matlab/+pruned_SS/pruned_state_space_system.m
+++ b/matlab/+pruned_SS/pruned_state_space_system.m
@@ -1196,6 +1196,25 @@
     dE_y(non_stationary_vars,:) = NaN;
 end
 
+if order == 3
+    % kron(xf(-1),kron(u,u)) has the mean kron(xf(-1),E_uu(:)) given the past: with this mean in the transition the innovations are white noise
+    M = kron(eye(x_nbr), E_uu(:));
+    W = struct('A', A, 'C', C, 'Varinov', Varinov);
+    W.A(:, id_z1_xf) = A(:, id_z1_xf) + B(:, id_inov6_xf_u_u)*M;
+    W.C(:, id_z1_xf) = C(:, id_z1_xf) + D(:, id_inov6_xf_u_u)*M;
+    W.Varinov(id_inov6_xf_u_u, id_inov6_xf_u_u) = Varinov(id_inov6_xf_u_u, id_inov6_xf_u_u) - kron(E_xfxf, E_uu(:)*E_uu(:)');
+    if compute_derivs
+        W.dA = dA; W.dC = dC; W.dVarinov = dVarinov;
+        for j = 1:totparam_nbr
+            dE = dE_uu(:, :, j);
+            dM = kron(eye(x_nbr), dE(:));
+            W.dA(:, id_z1_xf, j) = dA(:, id_z1_xf, j) + dB(:, id_inov6_xf_u_u, j)*M + B(:, id_inov6_xf_u_u)*dM;
+            W.dC(:, id_z1_xf, j) = dC(:, id_z1_xf, j) + dD(:, id_inov6_xf_u_u, j)*M + D(:, id_inov6_xf_u_u)*dM;
+            W.dVarinov(id_inov6_xf_u_u, id_inov6_xf_u_u, j) = dVarinov(id_inov6_xf_u_u, id_inov6_xf_u_u, j) - kron(dE_xfxf(:, :, j), E_uu(:)*E_uu(:)') - kron(E_xfxf, dE(:)*E_uu(:)' + E_uu(:)*dE(:)');
+        end
+    end
+    pruned_state_space.white = W;
+end
 %% Store into output structure
 pruned_state_space.indx = indx;
 pruned_state_space.indy = indy;
--- a/matlab/+identification/numerical_objective.m
+++ b/matlab/+identification/numerical_objective.m
@@ -99,6 +99,7 @@
     % This computes the spectral density g_omega where the interval [-pi;\pi] is discretized by grid_nbr points
     freqs = (0 : pi/(grid_nbr/2):pi);% we focus only on positive values including the 0 frequency
     tpos  = exp( sqrt(-1)*freqs); %Fourier frequencies
+    if isfield(pruned, 'white'), for q = fieldnames(pruned.white)', pruned.(q{1}) = pruned.white.(q{1}); end, end
     IA = eye(size(pruned.A,1));
     var_nbr = size(pruned.C,1);
     out = zeros(var_nbr^2*length(freqs),1);
--- a/matlab/+identification/get_jacobians.m
+++ b/matlab/+identification/get_jacobians.m
@@ -320,6 +320,7 @@
     freqs = (0 : pi/(grid_nbr/2):pi); % we focus only on positive frequencies
     tpos  = exp( sqrt(-1)*freqs); %positive Fourier frequencies
     tneg  = exp(-sqrt(-1)*freqs); %negative Fourier frequencies
+    if isfield(pruned, 'white'), for q = fieldnames(pruned.white)', pruned.(q{1}) = pruned.white.(q{1}); end, end
     IA = eye(size(pruned.A,1));
     if kronflag == -1
         %numerical derivative of spectral density
```

With the patch:

```
== spectrum3
order 1: variance of C 0.14133963, integral of its spectral density 0.14133963, ratio 1.000000
order 2: variance of C 0.21457332, integral of its spectral density 0.21457332, ratio 1.000000
order 3: variance of C 0.42428285, integral of its spectral density 0.42428285, ratio 1.000000
order 3: variance of C in a simulation of 2000000 periods 0.42737188
```
