% CMA-ES next to a region "without solution" (x < 1), where the objective returns the same large value, as
% osr.objective does. The start, x = 1.2, has a solution; the minimum is at x = 2.
% Run: addpath <dynare>/matlab; dynare_config; equalfunvals_start
options_ = default_option_values(struct('dname', 'e', 'fname', 'e', 'bytecode', false, 'block', false));
options_.silent_optimizer = true;
for seed = [34 41 47 53]
    rng(seed, 'twister');
    [x, f, ~, ~, ~, ~, info] = dynare_minimize_objective(@flat_objective, 1.2, 9, options_, [-5 3], {'x'}, [], []);
    fprintf('CHECK seed %d: x = %8.5f, f = %-11.5g generations %3d, stop: %s\n', seed, x, f, info.iterations, info.message);
end
