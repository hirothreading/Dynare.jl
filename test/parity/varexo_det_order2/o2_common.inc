// Nonlinear growth model (logs) with a deterministic exogenous variable g (government spending, in
// levels, non-zero steady state) entering the resource constraint nonlinearly. Static (y, i),
// predetermined (k), both (a) and purely forward (c) variables. Written for make_fixtures.m.
var y c k a i;
varexo e;
varexo_det g;
parameters alpha beta delta rho sigma;
alpha = 0.36;
beta = 0.99;
delta = 0.025;
rho = 0.9;
sigma = 2;
model;
exp(c)^(-sigma) = beta*exp(c(+1))^(-sigma)*(alpha*exp(a(+1))*exp(k)^(alpha-1) + 1 - delta);
exp(y) = exp(a)*exp(k(-1))^alpha;
exp(k) = exp(i) + (1-delta)*exp(k(-1));
exp(y) = exp(c) + exp(i) + g*exp(y)^0.5;
a = rho*a(-1) + e;
end;
initval;
g = 0.3;
k = 3.6;
c = 0.9;
y = 1.3;
i = -0.05;
a = 0;
end;
steady;
shocks;
var e; stderr 0.01;
var g;
periods 1 2 4;
values 0.4 0.35 0.33;
end;
