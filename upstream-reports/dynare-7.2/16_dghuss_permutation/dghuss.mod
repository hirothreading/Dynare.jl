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
