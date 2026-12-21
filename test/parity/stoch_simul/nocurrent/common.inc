// A model with a variable that appears only lagged and led (k), never at the current period:
// MATLAB's cycle reduction rejects it (dyn_first_order_solver.m: n_current < endo_nbr).
var y, k;
varexo e;
parameters rho, a;
rho = 0.9;
a = 0.5;
model;
y = rho*y(-1) + 0.1*k(-1) + e;
k(+1) = a*y;
end;
steady_state_model;
y = 0;
k = 0;
end;
shocks;
var e; stderr 0.01;
end;
