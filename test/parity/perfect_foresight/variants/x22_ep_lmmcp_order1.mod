// Tiny model with a lower bound (mixed complementarity problem) for extended_path(lmmcp) in
// make_fixtures_p4.m: the model of pf_lmmcp.mod with a stochastic shock. The scenario is
// appended by the script.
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
stderr 0.02;
end;

extended_path(periods=10, solver_periods=40, order=1, lmmcp);
