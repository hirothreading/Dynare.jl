// Stationary model with two deterministic exogenous variables with a non-zero steady state (initval),
// a static variable (r, w), a purely forward variable (pi), a predetermined variable (k) and a
// variable with a lag and a lead (y). Written for the varexo_det fixtures (make_fixtures_exodet.m).
var y pi r k w;
varexo e u;
varexo_det tau g;
parameters a1 a2 sig kap phi_pi phi_y delta;
a1 = 0.4;
a2 = 0.5;
sig = 0.3;
kap = 0.2;
phi_pi = 1.5;
phi_y = 0.5;
delta = 0.8;
model;
y = a1*y(+1) + a2*y(-1) - sig*(r - pi(+1)) + g + e;
pi = 0.9*pi(+1) + kap*y + tau;
r = phi_pi*pi + phi_y*y + u;
k = delta*k(-1) + (1-delta)*y;
w = y + 0.5*k + tau;
end;
initval;
tau = 0.02;
g = 0.1;
end;
shocks;
var e; stderr 0.01;
var u; stderr 0.005;
var tau;
periods 1:2 4;
values 0.05 0.03;
var g;
periods 3;
values 0.2;
end;
