function f = cmaes_objective(x, kind)
% The analytic objectives of the cmaes parity test (the same formulas are in test_cmaes.jl).
    n = numel(x);
    i = (1:n)';
    switch kind
      case 'quadratic'          % minimum 1 at 0.5, -0.25, 1/6, ...
        f = 1 + sum((x - 0.5*(-1).^(i-1)./i).^2);
      case 'correlated'
        d = x - 0.3;
        f = 1 + sum(d)^2 + 0.05*sum(i.*d.^2);
      case 'correlated_zero'
        d = x - 0.3;
        f = sum(d)^2 + 0.05*sum(i.*d.^2);
      case 'ellipsoid'          % condition number 1e6
        f = sum(10.^(6*(i-1)/(n-1)).*(x - 0.5).^2);
      case 'ellipsoid_extreme'  % condition number 1e18
        f = sum(10.^(18*(i-1)/(n-1)).*(x - 0.5).^2);
      case 'rosenbrock'
        f = sum(100*(x(2:n) - x(1:n-1).^2).^2 + (1 - x(1:n-1)).^2);
      case 'rastrigin'
        f = 10*n + sum(x.^2 - 10*cos(2*pi*x));
      case 'absolute'
        f = sum(abs(x - 1));
      case 'linear'
        f = -sum(x);
      case 'flat'               % the value of osr.objective without a solution
        f = 1e8;
      case {'large_value', 'nan_region', 'inf_region'}   % the minimum (1, 1) is just inside the region without solution
        f = 1 + sum((x - 1).^2);
        if sum(x) > 1.9
            values = struct('large_value', 1e8, 'nan_region', NaN, 'inf_region', Inf);
            f = values.(kind);
        end
      case 'minus_infinity'
        f = sum(x);
        if f < -1, f = -Inf; end
      case 'rough'
        f = 1 + sum(x.^2) + 0.1*sum(abs(sin(1000*x)));
      case 'irregular'          % no trend
        f = 1 + abs(sin(1e3*sum(i.*x)));
      otherwise
        error('cmaes_objective: unknown kind %s', kind);
    end
end
