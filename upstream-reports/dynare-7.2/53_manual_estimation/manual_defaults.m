% Defaults and limits of options of estimation that differ from the manual. Run: addpath <dynare>/matlab; dynare_config; manual_defaults
M = struct('dname', 'x', 'fname', 'x', 'bytecode', false, 'block', false);
o = default_option_values(M);
d = o.posterior_sampler_options.dsmh;
fprintf('CHECK dsmh: N = %d (manual: 20), K = %d (manual: 50)\n', d.N, d.K);
fprintf('CHECK initial_state_prior_std = %g (manual: 1)\n', o.particle.initial_state_prior_std);
for size0 = [0 1]
    o = default_option_values(M);
    o.posterior_sampler_options.posterior_sampling_method = 'slice';
    o.posterior_sampler_options.sampling_opt = sprintf('''initial_step_size'',%d', size0);
    o.mh_replic = 10;
    try
        check_posterior_sampler_options([], 'x', 'x', o, struct('lb', 0, 'ub', 1), struct('name', {{'a'}}, 'pshape', 1, 'p3', 0, 'p4', 1));
        fprintf('CHECK initial_step_size = %d: accepted\n', size0);
    catch e
        fprintf('CHECK initial_step_size = %d: %s\n', size0, e.message);
    end
end
