// exo_rbc.mod without its steady_state_model block (steady state solved numerically).
// exogenous-steady-state cases of make_fixtures_exo.m (copy of ../perfect_foresight/pf_rbc.mod).
// The scenario is appended by the script.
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


initval;
A = 1.2;
y = 1.2;
c = 0.9;
k = 12;
h = 0.3;
end;
endval;
A = 1.3;
y = 1.3;
c = 1;
k = 13;
h = 0.3;
end;
steady;
shocks;
var e;
stderr 0.01;
var u;
stderr 0.005;
end;
stoch_simul(order=1, irf=0, periods=0, nomoments, noprint, nograph);
