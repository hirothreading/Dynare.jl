// One state with a unit root: lyapunov_symm's scalar branch x = b/(1 - a^2), no unit-root test (README.md)
var x y;
varexo e u;
model(linear);
x = x(-1) + e;
y = 2*x + u;
end;
shocks;
var e; stderr 1;
var u; stderr 1;
end;
stoch_simul(order=1, irf=0, nograph, ar=2, contemporaneous_correlation, conditional_variance_decomposition=[1 4]);
