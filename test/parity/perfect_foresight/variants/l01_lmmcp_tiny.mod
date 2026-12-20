// Tiny model with a lower bound (mixed complementarity problem) for perfect_foresight_solver(lmmcp).
// x follows an AR(1) with a forward-looking term and cannot fall below -0.01; the shock pushes it below.
var x;
varexo e;
parameters rho_x, phi_x;
rho_x = 0.6;
phi_x = 0.3;

model;
x = rho_x*x(-1) + phi_x*x(+1) + e  _|_  x > -0.01;
end;

initval;
x = 0;
e = 0;
end;

steady;

shocks;
var e;
periods 1:3;
values -0.02;
end;

perfect_foresight_setup(periods=40);
perfect_foresight_solver(lmmcp);
