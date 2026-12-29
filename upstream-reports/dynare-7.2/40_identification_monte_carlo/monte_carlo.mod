// identification(prior_mc=N) with N > 1 and ordinary options. x has no shock at the draws where theta < 0.
//  CASE=1 no_identification_reducedform; CASE=2 checks_via_subsets; CASE=3 normalize_jacobians=0; CASE=4 only y is observed, so that the command adds
//  lags; CASE=5 a variable without shock at some draws, so that a row of a Jacobian is zero; CASE=6 the minimal system
//  has another size at some draws; CASE=0 a sample that works.
@#ifndef CASE
@#define CASE = 0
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
@#if CASE == 4
varobs y;
@#else
varobs y x;
@#endif
estimated_params;
rho, normal_pdf, 0.5, 0.1;
@#if CASE == 5
theta, normal_pdf, 0.3, 0.4;
@#elseif CASE == 6
theta, normal_pdf, -0.2, 0.4;
@#else
theta, normal_pdf, 0.3, 0.02;
@#endif
mu, normal_pdf, 0.2, 0.1;
sig, gamma_pdf, 0.4, 0.1;
end;
@#if CASE == 0
identification(prior_mc=10, tol_rank=1e-9, nograph);
@#endif
@#if CASE == 1
identification(prior_mc=10, tol_rank=1e-9, nograph, no_identification_strength, no_identification_reducedform);
@#endif
@#if CASE == 2
identification(prior_mc=10, tol_rank=1e-9, nograph, checks_via_subsets=1);
@#endif
@#if CASE == 3
identification(prior_mc=10, tol_rank=1e-9, nograph, normalize_jacobians=0);
@#endif
@#if CASE == 4
identification(prior_mc=10, tol_rank=1e-9, nograph);
@#endif
@#if CASE == 5
identification(prior_mc=10, tol_rank=1e-9, nograph);
@#endif
@#if CASE == 6
identification(prior_mc=12, tol_rank=1e-9, nograph);
@#endif
verbatim;
fprintf('CHECK CASE @{CASE}: the command ended\n');
end;
