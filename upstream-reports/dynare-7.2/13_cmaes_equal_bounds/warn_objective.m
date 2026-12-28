function f = warn_objective(x)
f = sum((x(:)./[1; 1e7] - 0.2).^2);
if x(1) >= 0.5, f = Inf; end
end
