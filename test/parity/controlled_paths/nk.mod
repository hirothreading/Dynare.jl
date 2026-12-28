// A small New Keynesian model with three shocks, linear equations and a steady state different from zero
// (rbar, pistar): for the cases on the policy rate path. Written for this folder.
var y pie r a;
varexo e_a e_u e_r;
parameters beta kappa sigma phi rho pistar rbar;
beta = 0.99; kappa = 0.1; sigma = 1; phi = 1.5; rho = 0.9; pistar = 0.5; rbar = 1;
@#ifdef LINEAR
model(linear);
@#else
model;
@#endif
  y = y(+1) - (r - rbar - pie(+1))/sigma + a;
  pie - pistar = beta*(pie(+1) - pistar) + kappa*y + e_u;
  r = rbar + pistar + phi*(pie - pistar) + e_r;
  a = rho*a(-1) + e_a;
end;
initval;
  y = 0; pie = pistar; r = rbar + pistar; a = 0;
end;
steady;
