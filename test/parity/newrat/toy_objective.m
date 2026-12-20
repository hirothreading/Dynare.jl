function [fval, info, exit_flag, DLIK, Hess] = toy_objective(x)
% Closed-form objective for the newrat parity test (see README.md): with the outputs of
% dsge_likelihood that newrat uses, i.e. the value, info, exit flag, and [-log prior; per-period
% terms]. Only +, -, *, / on exactly representable data, summed in a loop, so that MATLAB and
% Julia (test_newrat.jl, same formula) do the same floating-point operations; newrat's finite
% differences would amplify last-bit differences of library functions such as sin or exp.
n = 20;
lik = zeros(n, 1);
total = 0;
for t = 1:n
    y = mod(t, 7) / 8 - 0.375;
    c = mod(t, 5) / 4;
    g = x(1) + x(2) * x(2) * c + x(3) * x(1) * t / 16;
    d = y - g;
    lik(t) = 0.5 * (d * d);
    total = total + lik(t);
end
lnprior = -0.5 * (x(1) * x(1) + x(2) * x(2) + x(3) * x(3)) / 100;
fval = total - lnprior;
info = zeros(4, 1);
exit_flag = 1;
DLIK = [-lnprior; lik];
Hess = [];
end
