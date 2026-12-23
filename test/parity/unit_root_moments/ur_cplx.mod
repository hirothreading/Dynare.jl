// A complex pair of unit roots (exp(+-i pi/3): x = x(-1) - x(-2) + ex), a stationary AR(1) z and
// y = x + z (README.md)
var x z y;
varexo ex ez;
model(linear);
x = x(-1) - x(-2) + ex;
z = 0.9*z(-1) + ez;
y = x + z;
end;
shocks;
var ex; stderr 1;
var ez; stderr 1;
end;
stoch_simul(order=1, irf=0, nograph, ar=3, contemporaneous_correlation, conditional_variance_decomposition=[1 4]);
