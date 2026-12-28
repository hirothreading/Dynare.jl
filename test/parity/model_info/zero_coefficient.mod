// the parameter b is 0: the column of x in the Jacobians is 0, x is in the model but determined by nothing
var y x z;
varexo e;
parameters b;
b = 0;
model;
y = 0.5*y(-1) + e + b*x;
z = 0.9*z(+1) + b*x(-1) + y;
z = 0.9*z(+1) + b*x + y;
end;
