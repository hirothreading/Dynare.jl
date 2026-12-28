// Two observed autoregressive processes with correlated innovations, for a singular forecast error variance (cases.txt), and a
// third variable that no lag enters.
var gp_obs gy_obs s;
varexo e u;
parameters a b;
a = 0.9;
b = 0.5;
model;
gp_obs = a*gp_obs(-1) + e;
gy_obs = b*gy_obs(-1) + u + 0.3*e;
s = gp_obs + 2*gy_obs(-1) + e;
end;
varobs gp_obs gy_obs;
shocks;
var e; stderr 0.01;
var u; stderr 0.02;
end;
estimated_params;
a, beta_pdf, 0.8, 0.1;
b, beta_pdf, 0.5, 0.1;
stderr u, inv_gamma_pdf, 0.02, inf;
end;
