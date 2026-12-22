// A purely backward model whose second derivatives are not structurally zero (6*y(-1)), with the
// same equation as ../cubic/common.inc but without the forward-looking variable c.
var y;
varexo e;

parameters rho a;

rho = 0.5;
a = 1;

model;
y = rho*y(-1) + a*y(-1)^3 + e;
end;

steady_state_model;
y = 0;
end;

shocks;
var e; stderr 0.1;
end;
