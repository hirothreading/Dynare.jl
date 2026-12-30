// The three-equation New Keynesian model with three autoregressive shocks: with phi < 1 one explosive root is missing, and with
// rhov > 1 the shock v brings one that no forward-looking variable can offset: the right number, and the rank condition fails.
// kapv: an effect of x on v, with which rcond(Z22) is of the order of kapv (measured: README.md).
var x pi i v a m;
varexo ev ea em;
parameters beta kap phi rhov rhoa rhom kapv;
beta = 0.99; kap = 0.1; phi = 1.5; rhov = 0.5; rhoa = 0.8; rhom = 0.3; kapv = 0;
model(linear);
x = x(+1) - (i - pi(+1)) + v;
pi = beta*pi(+1) + kap*x + a;
i = phi*pi + m;
v = rhov*v(-1) + kapv*x + ev;
a = rhoa*a(-1) + ea;
m = rhom*m(-1) + em;
end;
shocks;
var ev; stderr 0.1;
var ea; stderr 0.1;
var em; stderr 0.1;
end;
