// a Jacobian with imaginary parts at a real steady state: the derivative of x*y^1.5 with respect to x at y = -1
var x y z;
varexo e;
model;
x = 0.5*x(-1) + e;
y = 0.5*y(-1) - 0.5;
z = 0.2*z(-1) + x*y^1.5;
end;
initval;
x = 0; y = -1; z = 0;
end;
