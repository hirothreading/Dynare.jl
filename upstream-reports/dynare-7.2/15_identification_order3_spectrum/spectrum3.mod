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
