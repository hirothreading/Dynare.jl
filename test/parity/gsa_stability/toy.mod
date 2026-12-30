// A small model whose solution can fail in every way: no steady state (a < 0: the square root), explosive roots (rho, b), indeterminacy (b), negative roots (b).
// Macro variables: UNIT = 1 adds a random walk; PRIORS = 0 leaves out the priors (maximum likelihood); NARROW = 1: priors within the stable region;
// ESTIMATION = 1: an estimation command first (toy_data.csv), which leaves the option prior_trunc behind it.
@#ifndef UNIT
@#define UNIT = 0
@#endif
@#ifndef PRIORS
@#define PRIORS = 1
@#endif
@#ifndef NARROW
@#define NARROW = 0
@#endif
@#ifndef ESTIMATION
@#define ESTIMATION = 0
@#endif
var y x w z;
varexo e u;
parameters a b rho sz;
a = 0.8; b = 1.5; rho = 0.6; sz = 0.3;
model;
y^2 = a + x;
x = rho*x(-1) + e;
w(+1) = b*w - x - 0.1*z;
@#if UNIT
z = z(-1) + sz*u;
@#else
z = 0.4*z(-1) + sz*u;
@#endif
end;
steady_state_model;
x = 0; z = 0; w = 0; y = sqrt(a);
end;
shocks;
var e; stderr 0.1;
var u; stderr 0.2;
end;
varobs y z;
estimated_params;
@#if NARROW
a, uniform_pdf, , , 0.5, 1;
b, uniform_pdf, , , 1.1, 2;
rho, beta_pdf, 0.5, 0.1;
stderr e, inv_gamma_pdf, 0.1, 0.05;
@#elseif PRIORS
a, uniform_pdf, , , -0.2, 1;
b, uniform_pdf, , , -2, 2;
rho, uniform_pdf, , , 0.4, 1.2;
sz, gamma_pdf, 0.3, 0.1;
stderr e, inv_gamma_pdf, 0.1, 0.05;
corr e, u, normal_pdf, 0, 0.2;
@#else
a, 0.8, -0.2, 1;
b, 1.5, -2, 2;
rho, 0.6, 0.4, 1.2;
stderr e, 0.1, 0.01, 1;
@#endif
end;
@#if ESTIMATION
estimated_params_init;
a, 0.8; b, 1.5; rho, 0.6; sz, 0.3; stderr e, 0.1; corr e, u, 0;
end;
@#if UNIT
estimation(datafile = 'toy_data.csv', mode_compute = 0, mh_replic = 0, diffuse_filter, nograph) y;
@#else
estimation(datafile = 'toy_data.csv', mode_compute = 0, mh_replic = 0, prior_trunc = 0.01, nograph) y;
@#endif
@#endif
