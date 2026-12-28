// a parameter of the model without a value: no steady state
var x y;
varexo e;
parameters rho b;
rho = 0.5;
model;
x = rho*x(-1) + e + 1;
y = b*x + 0.1*y(+1);
end;
