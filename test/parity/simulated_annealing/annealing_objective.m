function fval = annealing_objective(x, name)
% The analytic objectives of the replays (replays.txt). Only + - * /, floor and comparisons, in the order of SA_OBJECTIVES of
% test_simulated_annealing.jl.
n = numel(x);
switch name
    case 'rosenbrock'
        fval = 0;
        for i = 1:n-1
            a = x(i+1) - x(i)*x(i);
            b = 1 - x(i);
            fval = fval + 100*(a*a) + b*b;
        end
    case 'quadratic'
        % negative at its minimum
        fval = quadratic(x) - 5;
    case 'kink'
        fval = 0;
        for i = 1:n, fval = fval + i*absolute(x(i) - i/2); end
    case 'waves'
        % many local minima, by steps of a parabola
        fval = 0;
        for i = 1:n
            a = x(i) - 2*floor(x(i)/2) - 1;       % from -1 to 1
            fval = fval + a*a*(1 + x(i)*x(i)/50) + x(i)*x(i)/100;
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
    case 'constant'
        fval = 3;
    case 'steps'
        fval = floor(4*quadratic(x))/4;
    otherwise
        error('annealing_objective: %s', name);
end
end

function a = absolute(a)
if a < 0, a = -a; end
end

function f = quadratic(x)
f = 0;
for i = 1:numel(x)
    a = x(i) - i/4;
    f = f + i*(a*a);
    if i > 1, f = f + x(i-1)*x(i)/8; end
end
end
