// A derivative infinite at the steady state (sqrt at 0): the static and dynamic Jacobians hold Inf
var x y w;
varexo e;
parameters rho;
rho = 0.5;
model;
x = rho*x(-1) + e;
y = sqrt(x) + 0.5*y(-1);
w = 0.9*w(+1) + y;
end;
initval;
x = 0;
y = 0;
w = 0;
end;
