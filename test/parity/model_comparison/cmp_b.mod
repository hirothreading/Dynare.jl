// model_comparison's second model (a Laplace approximation only)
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
rho, uniform_pdf, , , 0, 1;
phi, beta_pdf, 0.5, 0.15;
theta, normal_pdf, 0.3, 0.1;
stderr e, inv_gamma_pdf, 0.01, inf;
stderr u, inv_gamma_pdf, 0.02, inf;
end;

estimation(datafile = cmp_data, mode_compute = 4, mh_replic = 0);
