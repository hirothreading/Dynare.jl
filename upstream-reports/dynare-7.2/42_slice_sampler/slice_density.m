function f = slice_density(x, edge)
% minus a log density that is nearly flat on (-1, 1); with edge = 1 it is Inf (no solution) within 1e-7 of the bounds
global EVALUATIONS
EVALUATIONS = EVALUATIONS + 1;
if EVALUATIONS > 5000, error('more than 5000 evaluations'); end
f = 0.001*x^2;
if edge && abs(x) > 1 - 1e-7, f = Inf; end
end
