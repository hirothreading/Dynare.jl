// Small RBC model for the perfect foresight fixtures (from test/models/example1pf/example1pf_endval.mod,
// Dynare test suite; inline MATLAB removed). A is a technology level (exogenous, steady value 1).
// The scenario (steady / shocks / endval / perfect_foresight_*) is appended by make_fixtures.m.
var y, c, k, a, h, b;
varexo e, u, A;

parameters beta, rho, alpha, delta, theta, psi, tau;

alpha = 0.36;
rho   = 0.95;
tau   = 0.025;
beta  = 0.99;
delta = 0.025;
psi   = 0;
theta = 2.95;

model;
c*theta*h^(1+psi)=(1-alpha)*y;
k = beta*(((exp(b)*c)/(exp(b(+1))*c(+1)))
    *(exp(b(+1))*alpha*y(+1)+(1-delta)*k));
y = exp(a)*A*(k(-1)^alpha)*(h^(1-alpha));
k = exp(b)*(y-c)+(1-delta)*k(-1);
a = rho*a(-1)+tau*b(-1) + e;
b = tau*a(-1)+rho*b(-1) + u;
end;

steady_state_model;
  K_Y = beta*alpha /(1 - beta*(1 - delta));
  H_Y = (A*K_Y^alpha)^(-1/(1 - alpha));
  C_Y = 1 - delta*K_Y;
  y = (theta*C_Y*H_Y^(1 + psi)/(1 - alpha))^(-1/(1 + psi));
  c = C_Y*y;
  k = K_Y*y;
  h = H_Y*y;
  a = 0;
  b = 0;
end;

initval;
A = 1;
end;
steady;
shocks(learnt_in=2020Q3);
var e;
periods 2020Q4;
values 0.01;
end;
endval(learnt_in=2021Q1);
A = 1.01;
end;
shocks(learnt_in=1);
var u;
periods 2;
values 0.01;
end;
perfect_foresight_with_expectation_errors_setup(first_simulation_period=2020Q1, last_simulation_period=2029Q4);
perfect_foresight_with_expectation_errors_solver(constant_simulation_length);
