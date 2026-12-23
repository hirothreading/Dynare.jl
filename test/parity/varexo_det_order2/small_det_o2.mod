// The linear varexo_det model of ../forecast/small_det.mod at order 2: stoch_simul falls back to order 1
// (zero Hessian); forecast then stops (options_.order is 2 again: simult_varexo_det needs dr.ghs2).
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
stoch_simul(order=2, irf=0, nograph);
forecast(periods=6, nograph);
