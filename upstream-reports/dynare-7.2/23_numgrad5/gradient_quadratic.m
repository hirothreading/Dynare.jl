% The numerical gradients that csminwel uses (key NumgradAlgorithm of optim), on a function whose gradient is known.
% Run: addpath <dynare>/matlab; dynare_config; gradient_quadratic
f = @quadratic;
x = [1; 2; 3];
exact = [x(2)+x(3); x(1)+x(3); x(1)+x(2)];
h = 1e-2;
fprintf('CHECK exact gradient                    : %.6f %.6f %.6f\n', exact);
f0 = f(x);
fprintf('CHECK NumgradAlgorithm  2 (numgrad2.m)  : %.6f %.6f %.6f\n', numgrad2(f, f0, x, 1e8, h));
fprintf('CHECK NumgradAlgorithm  3 (numgrad3.m)  : %.6f %.6f %.6f\n', numgrad3(f, f0, x, 1e8, h));
fprintf('CHECK NumgradAlgorithm  5 (numgrad5.m)  : %.6f %.6f %.6f\n', numgrad5(f, f0, x, 1e8, h));
fprintf('CHECK NumgradAlgorithm 13 (numgrad3_.m) : %.6f %.6f %.6f\n', numgrad3_(f, f0, x, 1e8, h));
fprintf('CHECK NumgradAlgorithm 15 (numgrad5_.m) : %.6f %.6f %.6f\n', numgrad5_(f, f0, x, 1e8, h));
