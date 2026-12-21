// varexo_det with a deterministic shock on a stochastic varexo in the same shocks block: MATLAB counts it in
// oo_.dr.exo_det_length (stochastic_solvers.m tests M_.det_shocks(i).exo_id, true for every shock).
// (Leads and lags of a varexo_det are rejected by the Dynare 7.2 preprocessor.)
var y c;
varexo e;
varexo_det tau;
parameters rho;
rho = 0.5;
model;
y = rho*y(-1) + 0.3*y(+1) + tau + e;
c = 0.5*c(-1) + 0.3*y(+1) + tau;
end;
shocks;
var e; stderr 0.01;
var tau;
periods 2:3;
values 0.1;
var e;
periods 6;
values 0;
end;
stoch_simul(order=1, irf=0, nograph);
forecast(periods=6, nograph);
