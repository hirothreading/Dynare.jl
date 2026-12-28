// The Jacobian finite, the Hessian infinite at the steady state (x^1.5 at 0); a parameter without
// a value
var x y w;
varexo e;
parameters rho unused;
rho = 0.5;
model;
x = rho*x(-1) + e;
y = x^1.5 + 0.5*y(-1);
w = 0.9*w(+1) + y;
end;
initval;
x = 0;
y = 0;
w = 0;
end;
