function g = objective_gradient(x, name, change)
% The gradients of the analytic objectives of ../solvopt/solvopt_objective.m, a column. Only + - * / and comparisons, in the order of SG_GRADIENTS of
% test_solvopt_gradient.jl. change: what the third field of replays.txt asks for instead of the gradient (the limit cases of solvopt.m).
n = numel(x);
g = zeros(n, 1);
switch name
    case 'rosenbrock'
        for i = 1:n-1
            a = x(i+1) - x(i)*x(i);
            b = 1 - x(i);
            g(i) = g(i) - 400*a*x(i) - 2*b;
            g(i+1) = g(i+1) + 200*a;
        end
    case {'quadratic', 'stripes'}
        g = quadratic(x);
    case 'scales'
        s = 1;
        for i = 1:n, g(i) = 2*s*(x(i) - i); s = s*1000; end
    case 'kink'
        for i = 1:n, g(i) = i*direction(x(i) - i/2); end
    case 'ravine'
        s = 1000*direction(x(2) - x(1)*x(1));
        g(1) = direction(x(1) - 1) - 2*s*x(1);
        g(2) = s;
    case 'corner'
        f = -Inf;
        for i = 1:n
            a = x(i) - 1; b = -(x(i) - 1)*i;
            if a > f, f = a; g(:) = 0; g(i) = 1; end
            if b > f, f = b; g(:) = 0; g(i) = -i; end
        end
    case {'wall_inf', 'wall_big', 'wall_nan'}
        g = quadratic(x);
        if x(1) > 1, g(:) = NaN; end        % as osr.objective
    case 'cliff'
        g = [-1; quadratic(x(2:n))];
    case 'cliff_far'
        g = [-3; quadratic(x(2:n))];
    case 'waves'
        for i = 1:n
            a = x(i) - 2*floor(x(i)/2) - 1;
            g(i) = 2*a*(1 + x(i)*x(i)/50) + a*a*x(i)/25 + x(i)/50;
        end
    case 'unused'
        g = [quadratic(x(1:n-1)); 0];
    case 'plateau'
        g = [quadratic(x(1:n-1)); 0];
        if x(n) < 0.9 && x(n) > -0.9, g(n) = direction(x(n)); end
    case 'flat'
        for i = 1:n, a = x(i) - 1; g(i) = 4*(a*a)*a/1000000; end
    case 'tub'
        for i = 1:n
            a = x(i) - 1;
            if a > 0.5, g(i) = 2*(a - 0.5); elseif a < -0.5, g(i) = 2*(a + 0.5); end
        end
    case {'constant', 'steps'}
    case 'descent'
        g(1:2) = -1;
    otherwise
        error('objective_gradient: %s', name);
end
switch change
    case ''
    case 'nan', g(:) = NaN;
    case 'nan_one', g(2) = NaN;
    case 'inf_one', g(2) = Inf;
    case 'zero', g(:) = 0;
    case 'small', g(:) = 0; g(1) = 1e-17;
    case 'nan_below', if x(1) < 1, g(:) = NaN; end
    case 'inf_below', if x(1) < 1, g(1) = -Inf; end
    case 'zero_below', if x(1) < 1, g(:) = 0; end
    case 'zero_between', if x(1) < 1 && x(1) > 0.5, g(:) = 0; end
    case 'zero_one', g(1) = 0;
    case 'reversed', g = -g;
    otherwise
        error('objective_gradient: %s', change);
end
end

function s = direction(a)
s = 0;
if a > 0, s = 1; elseif a < 0, s = -1; end
end

function g = quadratic(x)
n = numel(x);
g = zeros(n, 1);
for i = 1:n
    g(i) = 2*i*(x(i) - i/4);
    if i > 1, g(i) = g(i) + x(i-1)/8; end
    if i < n, g(i) = g(i) + x(i+1)/8; end
end
end
