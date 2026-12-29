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
