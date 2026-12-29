function gradient_check(what, M_, options_, estim_params_, bayestopt_, oo_)
% The analytic gradient of dsge_likelihood against two-sided finite differences of dsge_likelihood itself.
[dataset_, dataset_info] = makedataset(options_);
options_ = select_qz_criterium_value(options_);
bounds = prior_bounds(bayestopt_, options_.prior_trunc);
x = get_all_parameters(estim_params_, M_);
f = @(y, analytic) dsge_likelihood(y, dataset_, dataset_info, setfield(options_, 'analytic_derivation', analytic), M_, estim_params_, bayestopt_, bounds, ...
                                   oo_.dr, oo_.steady_state, oo_.exo_steady_state, oo_.exo_det_steady_state); %#ok<SFLD>
[value, ~, ~, g] = f(x, true);
fprintf('CHECK %s: value %.8f with the option, %.8f without\n', what, value, f(x, false));
for j = 1:numel(x)
    h = 1e-5; e = zeros(numel(x), 1); e(j) = h;
    fprintf('CHECK   derivative with respect to %-12s: analytic %12.6f, finite differences %12.6f\n', bayestopt_.name{j}, g(j), (f(x+e, false) - f(x-e, false))/(2*h));
end
end
