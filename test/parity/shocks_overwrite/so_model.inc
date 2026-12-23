// Small linear model with three shocks and two observed variables (measurement errors on y and c), for
// the shocks(overwrite) fixtures (make_fixtures.m). Each .mod file adds its shocks blocks.
var y c k;
varexo e u v;
parameters rho;
rho = 0.6;
model;
y = rho*y(-1) + e + 0.5*u;
c = 0.4*c(-1) + 0.3*y + u + v;
k = 0.9*k(-1) + 0.1*y + v;
end;
varobs y c;
shocks;
var e; stderr 0.01;
var u = 0.0004;
corr e, u = 0.3;
var v; stderr 0.02;
var y; stderr 0.05;
var c; stderr 0.04;
corr y, c = 0.2;
var e;
periods 2;
values 0.2;
end;
