function [fval, info, exit_flag] = simplex_objective(x, name)
% The analytic objectives of the replays (replays.txt), with the outputs of dsge_likelihood.m that the simplex routine reads: the
% value and, third, the exit flag (0: no solution at x). Only + - * / and floor, in the order of SX_OBJECTIVES of test_simplex.jl.
info = zeros(4, 1);
exit_flag = 1;
n = numel(x);
switch name
    case 'rosenbrock'
        fval = rosenbrock(x);
    case 'quadratic'
        % negative at its minimum
        fval = quadratic(x) - 5;
    case 'steps'
        % constant on pieces: ties and shrinks
        fval = floor(16*rosenbrock(x))/16;
    case 'mckinnon'
        if x(1) <= 0, fval = 360*(x(1)*x(1)); else, fval = 6*(x(1)*x(1)); end
        fval = fval + x(2) + x(2)*x(2);
    case {'wall_inf', 'wall_big', 'start_inf', 'nan_region'}
        % the minimum of the quadratic is inside, a region without solution next to the start
        fval = quadratic(x);
        if x(1) > 1
            switch name
                case 'wall_inf', fval = Inf; exit_flag = 0;   % as dsge_likelihood.m
                case 'wall_big', fval = 1e8;                  % as osr.objective
                case 'start_inf', fval = Inf;
                case 'nan_region', fval = NaN;
            end
        end
    case 'jump'
        % the smallest values are next to a jump
        fval = quadratic(x(2:n));
        if x(1) < 1, fval = fval - x(1); else, fval = fval + 100 + x(1); end
    case 'steep'
        % large differences of the values in a small simplex: MATLAB's "improving too slowly"
        fval = 0;
        for i = 1:n, a = x(i) - 1; if a < 0, a = -a; end, fval = fval + 10000000*a; end
    case 'flat'
        fval = 0;
        for i = 1:n, fval = fval + (x(i) - 1)*(x(i) - 1)/1000000; end
    case 'zero_wall'
        % no solution at the step of a zero element
        fval = quadratic(x);
        if x(2) > 0.0001, fval = Inf; exit_flag = 0; end
    otherwise
        error('simplex_objective: %s', name);
end
if ~exit_flag, info(1) = 1; end
end

function f = rosenbrock(x)
f = 0;
for i = 1:numel(x)-1
    a = x(i+1) - x(i)*x(i);
    b = 1 - x(i);
    f = f + 100*(a*a) + b*b;
end
end

function f = quadratic(x)
f = 0;
for i = 1:numel(x)
    a = x(i) - i/4;
    f = f + i*(a*a);
    if i > 1, f = f + x(i-1)*x(i)/8; end
end
end
