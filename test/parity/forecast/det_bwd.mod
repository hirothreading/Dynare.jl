// varexo_det in a purely backward model: MATLAB's stochastic_solvers.m refuses it.
var y c;
varexo e;
varexo_det tau;
model;
y = 0.5*y(-1) + tau + e;
c = 0.3*c(-1) + y;
end;
shocks;
var e; stderr 0.01;
var tau;
periods 1;
values 0.1;
end;
stoch_simul(order=1, irf=0, nograph);
