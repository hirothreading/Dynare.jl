function [f, info, exit_flag] = simplex_objective(x)
global EVALS POINTS
EVALS = EVALS + 1;
POINTS(end+1, :) = x(:)';
if EVALS > 2000, error('more than 2000 evaluations'); end
info = 0;
exit_flag = x(1) <= 1e-4;     % no solution for x(1) > 0.0001 (the first step from 0 is 0.00025)
f = sum((x(:) + 1).^2);
if ~exit_flag, f = 1e8; end
end
