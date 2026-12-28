// A redundant equation: the static and the dynamic Jacobians singular (the collinear equations),
// the initial values a steady state
var x y z;
varexo e;
model;
x + y = e;
2*x + 2*y = 2*e;
z = 0.5*z(-1) + 0.1*x(+1);
end;
initval;
x = 0;
y = 0;
z = 0;
end;
