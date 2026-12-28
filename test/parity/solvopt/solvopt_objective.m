function fval = solvopt_objective(x, name)
% The analytic objectives of the replays (replays.txt). Only + - * / and comparisons, in the order of SV_OBJECTIVES of test_solvopt.jl.
n = numel(x);
switch name
    case 'rosenbrock'
        fval = rosenbrock(x);
    case 'quadratic'
        % negative at its minimum
        fval = quadratic(x) - 5;
    case 'scales'
        % curvatures 1e6 apart
        fval = 0;
        s = 1;
        for i = 1:n, a = x(i) - i; fval = fval + s*(a*a); s = s*1000; end
    case 'kink'
        % not smooth: a sum of absolute values
        fval = 0;
        for i = 1:n, fval = fval + i*absolute(x(i) - i/2); end
    case 'ravine'
        % not smooth, narrow: the search jumps from one side to the other
        fval = absolute(x(1) - 1) + 1000*absolute(x(2) - x(1)*x(1));
    case 'corner'
        % the largest of several planes
        fval = -Inf;
        for i = 1:n
            a = x(i) - 1; b = -(x(i) - 1)*i;
            if a > fval, fval = a; end
            if b > fval, fval = b; end
        end
    case {'wall_inf', 'wall_big', 'wall_nan'}
        % a region without solution next to the start; the minimum of the quadratic is elsewhere
        fval = quadratic(x);
        if x(1) > 1
            switch name
                case 'wall_inf', fval = Inf;     % as dsge_likelihood.m
                case 'wall_big', fval = 1e8;     % as osr.objective
                case 'wall_nan', fval = NaN;
            end
        end
    case 'cliff'
        % the smallest values are next to a region without solution
        fval = quadratic(x(2:n)) - x(1);
        if x(1) > 1, fval = Inf; end
    case 'cliff_far'
        % the same, the region is far from the start: the line search meets it
        fval = quadratic(x(2:n)) - 3*x(1);
        if x(1) > 50, fval = NaN; end
    case 'waves'
        % many local minima, by steps of a parabola
        fval = 0;
        for i = 1:n
            a = x(i) - 2*floor(x(i)/2) - 1;       % from -1 to 1
            fval = fval + a*a*(1 + x(i)*x(i)/50) + x(i)*x(i)/100;
        end
    case 'stripes'
        % smaller values in stripes: the best point of the search isn't the last one
        a = x(1) - floor(x(1));
        fval = quadratic(x);
        if a < 0.25, fval = fval - 3; else, fval = fval - 0; end
    case 'unused'
        % the last element has no effect
        fval = quadratic(x(1:n-1));
    case 'plateau'
        % the last element has an effect only below 0.9 in absolute value, where the value is smaller
        fval = quadratic(x(1:n-1)) + 1;
        a = absolute(x(n));
        if a < 0.9, fval = fval - (0.9 - a); end
    case 'flat'
        fval = 0;
        for i = 1:n, a = x(i) - 1; fval = fval + (a*a)*(a*a)/1000000; end
    case 'tub'
        % constant around the minimum: the gradient is zero there
        fval = 0;
        for i = 1:n, a = absolute(x(i) - 1) - 0.5; if a > 0, fval = fval + a*a; end, end
    case 'constant'
        fval = 3;
    case 'descent'
        % no minimum, minus infinity after a while
        fval = -x(1) - x(2);
        if x(1) > 1000, fval = -Inf; end
    case 'steps'
        fval = floor(16*rosenbrock(x))/16;
    otherwise
        error('solvopt_objective: %s', name);
end
end

function a = absolute(a)
if a < 0, a = -a; end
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
