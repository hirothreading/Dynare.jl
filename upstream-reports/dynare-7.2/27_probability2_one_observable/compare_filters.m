function compare_filters(cases, M_, options_, estim_params_, bayestopt_, oo_)
% The log likelihood of the nonlinear filters against the Kalman filter's, for a model that is linear up to terms of 1e-7, so that
% the Kalman filter gives the exact likelihood. cases: {description, changes of the structure o = options_; ...}
[dataset_, dataset_info] = makedataset(options_);
options_ = select_qz_criterium_value(options_);
bounds = prior_bounds(bayestopt_, options_.prior_trunc);
x = get_all_parameters(estim_params_, M_);
prior = priordens(x, bayestopt_.pshape, bayestopt_.p6, bayestopt_.p7, bayestopt_.p3, bayestopt_.p4);
arguments = {M_, estim_params_, bayestopt_, bounds, oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state};
o = options_; o.order = 1;
fprintf('CHECK %-62s %10.3f\n', 'Kalman filter (order = 1)', -dsge_likelihood(x, dataset_, dataset_info, o, arguments{:}) - prior);
for k = 1:size(cases, 1)
    o = options_;
    eval(cases{k, 2});
    fprintf('CHECK %-62s %10.3f\n', cases{k, 1}, -non_linear_dsge_likelihood(x, dataset_, dataset_info, o, arguments{:}) - prior);
end
end
