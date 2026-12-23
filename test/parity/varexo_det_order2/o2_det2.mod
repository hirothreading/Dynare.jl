// varexo_det at order 2 with two deterministic exogenous variables (g: government spending, tau: a tax on
// capital income in the Euler equation, both with a non-zero steady state), shocks in periods 1, 2, 3, 5
// and a deterministic shock on the stochastic e in period 7 (MATLAB counts it in exo_det_length: 7). The
// shock e is multiplied by (1+tau): a nonzero cross derivative of a shock and a varexo_det (ghuud).
var y c k a i;
varexo e;
varexo_det g tau;
parameters alpha beta delta rho sigma;
alpha = 0.36;
beta = 0.99;
delta = 0.025;
rho = 0.9;
sigma = 2;
model;
exp(c)^(-sigma) = beta*exp(c(+1))^(-sigma)*((1-tau)*alpha*exp(a(+1))*exp(k)^(alpha-1) + 1 - delta);
exp(y) = exp(a)*exp(k(-1))^alpha;
exp(k) = exp(i) + (1-delta)*exp(k(-1));
exp(y) = exp(c) + exp(i) + g*exp(y)^0.5*(1+tau);
a = rho*a(-1) + e*(1+tau);
end;
initval;
g = 0.3;
tau = 0.1;
k = 3.3;
c = 0.8;
y = 1.2;
i = -0.15;
a = 0;
end;
steady;
shocks;
var e; stderr 0.01;
var g;
periods 1:2;
values 0.4;
var tau;
periods 3 5;
values 0.15 0.12;
var e;
periods 7;
values 0;
end;
stoch_simul(order=2, irf=0, nograph);
set_dynare_seed(11);
forecast(periods=8, nograph);
