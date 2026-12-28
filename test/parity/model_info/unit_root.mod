// A unit root: the static Jacobian is singular (collinear variables and equations), check's
// eigenvalue of modulus 1; the residuals at initial values that are not a steady state
var x y z;
varexo e;
parameters a;
a = 0.5;
model;
[name='random walk']
x = x(-1) + e;
y = a*y(-1) + x;
z = y(+1) + 0.1*z(-1);
end;
initval;
x = 1;
y = 2.5;
z = 1;
end;
initval;
x = 1;
y = 2;
z = 20/9;
end;
