// a derivative that is NaN (0/0) at the steady state: x*sqrt(x) at 0, whose residual is 0
var x y;
varexo e;
model;
x = 0.5*x(-1) + e;
y = 0.5*y(-1) + x*sqrt(x) + x(+1)*sqrt(x(+1));
end;
