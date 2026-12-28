% The simplex (mode_compute = 8, opt_algo = 8) with a start that has a zero element whose first step has no solution.
% The objective has no solution (exit flag 0) for x(1) > 0.0001. The script stops it after 2000 evaluations.
% Run: addpath <dynare>/matlab; dynare_config; simplex_loop
global EVALS POINTS
EVALS = 0; POINTS = [];
options_ = default_option_values(struct('dname', 'loop', 'fname', 'loop', 'bytecode', false, 'block', false));
try
    x = dynare_minimize_objective(@simplex_objective, [0; 1], 8, options_, [], {'a'; 'b'}, [], []);
    fprintf('CHECK the search ended: x = %g %g\n', x);
catch e
    fprintf('CHECK stopped: %s\n', e.message);
end
fprintf('CHECK evaluations: %d, distinct points: %d\n', EVALS, size(unique(POINTS, 'rows'), 1));
disp_points = unique(POINTS, 'rows');
for k = 1:size(disp_points, 1), fprintf('CHECK   x = %.6g %.6g\n', disp_points(k, :)); end
