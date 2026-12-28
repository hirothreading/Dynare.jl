var y x;
varexo e;
varexo_det d;
parameters rho a b;
rho = 0.5; a = 1; b = 2;
model;
y = rho*y(-2) + e(-1) + a*d + 1;
x = b*y(+2);
end;
