// a maximum likelihood estimation (model_comparison: Dynare's message)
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

steady;
check;

varobs y x;

estimated_params;
rho, 0.6;
phi, 0.5;
end;

estimation(datafile = cmp_data, mode_compute = 4);

