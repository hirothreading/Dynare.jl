// The model of cmp_a.mod without estimation: the current model of the cases of cases.txt.
var y x;
varexo e u;
parameters rho phi theta;
rho = 0.6; phi = 0.4; theta = 0.2;

model(linear);
y = rho*y(-1) + theta*x + e;
x = phi*x(-1) + u;
end;

shocks;
var e; stderr 0.01;
var u; stderr 0.02;
end;

