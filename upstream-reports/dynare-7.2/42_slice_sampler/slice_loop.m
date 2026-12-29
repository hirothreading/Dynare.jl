% slice_sampler.m with one parameter, uniform on [-1, 1], and a density that is nearly flat but has no solution within 1e-7 of the bounds.
% The density stops the sampler with an error after 5000 evaluations. Run: addpath <dynare>/matlab; dynare_config; slice_loop
global EVALUATIONS
options = default_option_values(struct('dname', 'x', 'fname', 'x', 'bytecode', false, 'block', false));
mkdir('x/metropolis');
o = options.posterior_sampler_options.slice;     % the default options of the sampler, but for the step
o.W1 = 0.01*2;                                   % initial_step_size = 0.01, times the length of the interval
o.curr_block = 1;
o.use_prior_draws.mh_blck = false;
prior = struct('pshape', 5, 'p3', -1, 'p4', 1, 'p6', -1, 'p7', 1);
prior.name = {'a'};
for edge = [0 1]
    EVALUATIONS = 0;
    rng(1);
    try
        [x, ~, neval] = slice_sampler(@(x, varargin) slice_density(x, edge), 0, [-1 1], o, [], [], struct('prior_trunc', 1e-10), struct('dname', 'x'), [], prior);
        fprintf('CHECK no solution near the bounds: %d. One draw: %.4f, after %d evaluations\n', edge, x, neval);
    catch e
        fprintf('CHECK no solution near the bounds: %d. Stopped: %s\n', edge, e.message);
    end
end
% the option use_prior_draws, "Particularly useful if the initial draw is infeasible" (manual), from an infeasible point
o.use_prior_draws.status = true;
o.use_prior_draws.mh_blck = true;
EVALUATIONS = 0;
o.last_posterior = -slice_density(-1, 1);
EVALUATIONS = 0;
try
    x = slice_sampler(@(x, varargin) slice_density(x, 1), -1, [-1 1], o, [], [], struct('prior_trunc', 1e-10), struct('dname', 'x'), [], prior);
    fprintf('CHECK use_prior_draws from an infeasible start: draw %.4f\n', x);
catch e
    fprintf('CHECK use_prior_draws from an infeasible start: %s\n', e.message);
end
