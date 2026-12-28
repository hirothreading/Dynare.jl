// model_info of a model with auxiliary variables: leads and lags of two periods and more, of the
// exogenous variables, an expectation, a purely static variable; no block information
var y c k x w z;
varexo e u;
parameters a b;
a = 0.5;
b = 0.9;
model;
y = a*y(-1) + 0.1*y(-3) + e(-2) + u;
c = b*c(+1) + 0.1*c(+3) + 0.2*y + u(+1);
k = 0.3*k(-1) + 0.1*EXPECTATION(-1)(c(+1)) + e;
x = 0.5*x(-1) + 0.2*x(+1) + w;
w = y + c;
z = diff(y) + 0.1*z(-1);
end;
