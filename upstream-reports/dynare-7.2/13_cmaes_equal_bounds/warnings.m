% Warnings of cmaes.m that dynare_minimize_objective.m means to turn off: bounds of very different width (first
% warning) and an objective that is Inf in a part of the box (second warning).
% Run: addpath <dynare>/matlab; dynare_config; warnings
options_ = default_option_values(struct('dname', 'w', 'fname', 'w', 'bytecode', false, 'block', false));
rng(1);
x = dynare_minimize_objective(@warn_objective, [0.1; 1e6], 9, options_, [0 1; 0 1e7], {'a'; 'b'}, [], []);
fprintf('CHECK x = %g %g\n', x);
