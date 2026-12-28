// A variable absent from the current period: the contemporaneous Jacobian is singular
var y x;
varexo e;
parameters b;
b = 0.9;
model;
y = 0.5*y(-1) + 0.1*x(-1) + e;
x(+1) = b*y;
end;
initval;
y = 0;
x = 0;
end;
