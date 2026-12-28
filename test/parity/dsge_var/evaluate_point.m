function r = evaluate_point(point, B, with_var)
% dsge_var_likelihood at a point of fixed_points.m: quantity, values (make_fixtures.m, make_noise.m); with_var: also the VAR
global M_ oo_ options_ estim_params_ bayestopt_ dataset_ dataset_info
[~, x, weight] = deal(point{:});
o = select_qz_criterium_value(options_);     % dynare_estimation_1.m resets the criterium at its end
M = M_;
M.params(strcmp(M_.param_names, 'dsge_prior_weight')) = weight;
f = @() dsge_var_likelihood(x, dataset_, dataset_info, o, M, estim_params_, bayestopt_, B, oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
[fval, info] = f();
lnprior = priordens(x, bayestopt_.pshape, bayestopt_.p6, bayestopt_.p7, bayestopt_.p3, bayestopt_.p4);
r = {'x', x; 'weight', weight; 'fval', fval; 'info1', info(1); 'info4', 0; 'lnprior', lnprior};
if info(1) ~= 0
    r{5, 2} = info(4);
elseif with_var
    % (where the point is rejected before the solution of the model, asking for the outputs after the fifth is an error in MATLAB)
    [~, ~, ~, ~, ~, ~, ~, PHI, SIGMA, iXX, prior] = f();
    r = [r; {'PHI_tilde', PHI; 'SIGMA_u_tilde', SIGMA; 'iXX', iXX; 'PHI_star', prior.PHI_star; 'SIGMA_u_star', prior.SIGMA_u_star}];
end
end
