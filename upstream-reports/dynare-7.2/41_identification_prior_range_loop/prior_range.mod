// identification with prior_range=1 (uniform draws from the prior range) and a prior with an infinite support:
//   CASE=1: a gamma prior, support [0, Inf);  CASE=2: a normal prior.
@#ifndef CASE
@#define CASE = 1
@#endif
var y x;
varobs y x;
varexo e u;
parameters rho mu sig;
rho = 0.5; mu = 0.2; sig = 1;
model;
x = rho*x(-1) + e;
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
estimated_params;
rho, beta_pdf, 0.5, 0.1;
@#if CASE == 1
sig, gamma_pdf, 1, 0.2;
@#else
mu, normal_pdf, 0.2, 0.1;
@#endif
end;
identification(prior_mc=5, prior_range=1, prior_trunc=0.05, nograph);
verbatim;
fprintf('CHECK CASE @{CASE}: the command ended\n');
end;
