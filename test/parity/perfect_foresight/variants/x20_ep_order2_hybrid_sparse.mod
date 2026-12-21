// RBC model of pf_rbc.mod for the extended-path fixtures of make_fixtures_p4.m, with the
// technology level A a parameter (in pf_rbc.mod A is an exogenous variable with steady state 1;
// MATLAB's extended path sets every exogenous variable of the first period to its shock, so A
// is 0 there and the paths of y and h are degenerate). The scenario is appended by the script.
var y, c, k, a, h, b;
varexo e, u;

parameters beta, rho, alpha, delta, theta, psi, tau, A;

alpha = 0.36;
rho   = 0.95;
tau   = 0.025;
beta  = 0.99;
delta = 0.025;
psi   = 0;
theta = 2.95;
A     = 1;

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

steady;
shocks;
var e;
stderr 0.01;
var u;
stderr 0.005;
end;
extended_path(periods=10, solver_periods=40, order=2, number_of_quadrature_nodes=3, tree=sparse, hybrid);
