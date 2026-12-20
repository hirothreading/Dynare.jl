// Small model with two lags (state x has lags 1 and 2; c is forward looking) used by the small_commands fixtures.
var x c;
varexo e;
parameters rho1 rho2;
rho1 = 0.5;
rho2 = 0.2;

model;
x = rho1*x(-1) + rho2*x(-2) + e;
c = 0.5*x + 0.5*c(+1);
end;

initval;
x = 0;
c = 0;
e = 0;
end;

steady;

shocks;
var e; stderr 0.01;
end;
