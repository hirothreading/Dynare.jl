// model_comparison of cmp_a, cmp_b (run before) and this model: priors, rescaling, the marginal densities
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
rho, normal_pdf, 0.5, 0.2;
phi, beta_pdf, 0.5, 0.15;
theta, normal_pdf, 0.3, 0.1;
stderr e, inv_gamma_pdf, 0.01, inf;
stderr u, inv_gamma_pdf, 0.02, inf;
end;

estimation(datafile = cmp_data, mode_compute = 4, mh_replic = 300, mh_nblocks = 1, mh_jscale = 0.8);

model_comparison cmp_a(0.3) cmp_b(0.3) cmp_compare(0.4);
model_comparison cmp_a cmp_compare;
model_comparison cmp_a(1) cmp_b(1) cmp_compare(1);
model_comparison cmp_a(2) cmp_compare(3);
model_comparison (marginal_density = laplace) cmp_compare(0.5) cmp_a(0.5);
model_comparison (marginal_density = modifiedharmonicmean) cmp_a(0.25) cmp_compare(0.75);
model_comparison (marginal_density = modifiedharmonicmean) cmp_a cmp_b;
