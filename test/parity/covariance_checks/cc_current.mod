// A variable (x) that never appears in the current period (check_model.m's warning), stoch_simul only (without
// noprint: MATLAB's stoch_simul then raises the error of a failed solution instead of returning it silently).
var y c x;
varexo e;
parameters rho;
rho = 0.6;
model;
y = rho*y(-1) + e;
c = 0.5*c(+1) + y + x(-1);
x(+1) = 0.5*y;
end;
shocks;
var e; stderr 0.1;
end;
stoch_simul(order=1, irf=0, nograph);
