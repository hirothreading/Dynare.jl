// a derivative infinite with respect to the auxiliary variable of a lagged shock, and of an exogenous lead
var x y;
varexo e u;
model;
x = 0.5*x(-1) + e + u;
y = 0.5*y(-1) + sqrt(e(-2)) + sqrt(u(+1));
end;
