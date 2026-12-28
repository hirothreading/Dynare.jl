// A small model for the limit cases, written for this test. x has no shock where theta < 0: rho and theta are not identified there, and x is not a state of the
// minimal system. RHO: the mean and the standard deviation of the prior of rho; ONE: only one estimated parameter; NOPRIOR: estimated_params without priors; OBSY: only y is observed.
@#ifndef RHO
@#define RHO = "0.5, 0.1"
@#endif
@#ifndef THETA
@#define THETA = "0.3, 0.4"
@#endif
var y x;
varexo e u;
parameters rho theta mu sig;
rho = 0.5; theta = 0.3; mu = 0.2; sig = 0.4;
model;
x = rho*x(-1) + max(theta, 0)*e;
y = mu + x + sig*u;
end;
steady_state_model;
x = 0;
y = mu;
end;
shocks;
var e; stderr 1;
var u; stderr 1;
end;
@#ifdef OBSY
varobs y;
@#else
varobs y x;
@#endif
estimated_params;
@#ifdef NOPRIOR
rho, 0.5;
mu, 0.2;
sig, 0.4;
@#else
@#ifdef ONE
rho, normal_pdf, @{RHO};
@#else
rho, normal_pdf, @{RHO};
theta, normal_pdf, @{THETA};
mu, normal_pdf, 0.2, 0.1;
sig, gamma_pdf, 0.4, 0.1;
@#endif
@#endif
end;
