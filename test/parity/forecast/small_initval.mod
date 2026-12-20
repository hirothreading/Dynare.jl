// Does forecast start at initval or at the steady state? (manual: initval; code: oo_.dr.ys)
var y k;
varexo e;
parameters rho;
rho = 0.9;
model;
k = rho*k(-1) + 1 + e;
y = 2*k;
end;
initval;
k = 3;
y = 6;
e = 0;
end;
shocks;
var e; stderr 0.1;
end;
stoch_simul(order=1, irf=0, nograph);
forecast(periods=5, nograph);
