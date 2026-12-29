% sylvester3.m solves a*x + b*x*c = d. The residual when a 2 x 2 block of the real Schur form of c begins at column n, the number of rows of a.
% Run: addpath <dynare>/matlab; dynare_config; sylvester_blocks
n = 3;
rng(1);
a = eye(n) + 0.1*randn(n); b = 0.3*randn(n);
d = randn(n, 5);
for first = 1:4
    t = diag([0.5 0.4 0.3 0.35 0.2]) + 0.1*triu(ones(5), 1);
    t(first:first+1, first:first+1) = [0.3 0.6; -0.6 0.3];
    x = sylvester3(a, b, t, d);
    fprintf('CHECK 2 x 2 block at column %d, n = %d: largest residual %.2e\n', first, n, max(max(abs(a*x + b*x*t - d))));
end
