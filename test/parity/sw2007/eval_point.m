function [fval, info, lprior, ss] = eval_point(x, M_, estim_params_, oo_, options_, bayestopt_)
% Minus the log posterior kernel at the parameter vector x (dsge_likelihood, as the objective
% function of dynare_estimation_1.m: bounds are the prior bounds intersected with the lower and
% upper bounds of estimated_params), the info vector of dsge_likelihood, and the log prior.
% ss is the steady state that dsge_likelihood used (empty where it fails).
% fval is Inf with info(1) ~= 0 where dsge_likelihood fails. Uses MATLAB Dynare 7.2 routines only.
[dataset_, dataset_info] = makedataset(options_);
options_ = select_qz_criterium_value(options_);
[~, ~, ~, lb, ub] = set_prior(estim_params_, M_, options_);
bounds = prior_bounds(bayestopt_, options_.prior_trunc);
bounds.lb = max(bounds.lb, lb);
bounds.ub = min(bounds.ub, ub);
[fval, info, ~, ~, ~, ss] = dsge_likelihood(x, dataset_, dataset_info, options_, M_, estim_params_, bayestopt_, bounds, ...
                               oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state);
lprior = priordens(x, bayestopt_.pshape, bayestopt_.p6, bayestopt_.p7, bayestopt_.p3, bayestopt_.p4);
end
