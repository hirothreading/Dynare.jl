// The asymptotic information matrix of identification for a stationary model, with the initial variance of the Kalman filter
// computed from the unconditional variance (the default) and with diffuse_filter. The likelihood is the same one.
@#ifndef DIFFUSE
@#define DIFFUSE = 0
@#endif
var y c;
varobs y c;
varexo e u;
parameters rho a;
rho = 0.95; a = 0.3;
model(linear);
y = rho*y(-1) + e;
c = a*c(-1) + u;
end;
shocks;
var e; stderr 1;
var u; stderr 1;
end;
steady;
estimated_params;
rho, 0.95, beta_pdf, 0.9, 0.05;
a, 0.3, beta_pdf, 0.3, 0.1;
stderr e, 1, inv_gamma_pdf, 1, 2;
end;
set_dynare_seed(1);
@#if DIFFUSE
identification(parameter_set=calibration, periods=100, nograph, diffuse_filter);
@#else
identification(parameter_set=calibration, periods=100, nograph);
@#endif
verbatim;
r = load([M_.dname '/identification/' M_.fname '_identif.mat']);
H = r.ide_hess_point.AHess;
fprintf('CHECK DIFFUSE=@{DIFFUSE}: diagonal of the information matrix: stderr e %.4f, rho %.4f, a %.4f\n', diag(H));
end;
