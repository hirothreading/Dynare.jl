function f = flat_objective(x)
if x < 1
    f = 1e8;
else
    f = (x - 2)^2;
end
end
