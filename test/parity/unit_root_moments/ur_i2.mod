// A double unit root (Jordan block: v is a random walk, x = x(-1) + v is I(2)), a stationary AR(1) s,
// q = x + s (nonstationary) and the stationary second difference ddx (README.md)
var v x s q dx ddx;
varexo ev es;
model(linear);
v = v(-1) + ev;
x = x(-1) + v;
s = 0.5*s(-1) + es;
q = x + s;
dx = x - x(-1);
ddx = dx - dx(-1);
end;
shocks;
var ev; stderr 1;
var es; stderr 2;
end;
stoch_simul(order=1, irf=0, nograph, ar=3, contemporaneous_correlation, conditional_variance_decomposition=[1 4]);
