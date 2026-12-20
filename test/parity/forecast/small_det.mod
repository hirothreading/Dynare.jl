// Forecast with deterministic exogenous variables (the manual's varexo_det example, scaled down).
var y c;
varexo e;
varexo_det tau;
parameters rho gam;
rho = 0.8;
gam = 0.5;
model;
y = rho*y(-1) + 0.2*y(+1) + e + tau;
c = gam*c(-1) + 0.3*y;
end;
shocks;
var e; stderr 0.01;
var tau;
periods 1:3;
values 0.05;
end;
stoch_simul(order=1, irf=0, nograph);
forecast(periods=6, nograph);
