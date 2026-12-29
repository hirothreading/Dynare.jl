// identification with language=julia. STEADY=1 uses STEADY_STATE() in the model.
@#ifndef STEADY
@#define STEADY = 0
@#endif
var y c;
varexo e;
parameters rho a;
rho = 0.8; a = 0.5;
model;
@#if STEADY
y = rho*y(-1) + a*(c - STEADY_STATE(c)) + e;
@#else
y = rho*y(-1) + a*c + e;
@#endif
c = exp(rho*y) + exp(rho*y)*a*c(+1);
end;
initval;
y = 0; c = 2;
end;
shocks;
var e; stderr 1;
end;
varobs y;
identification(order=1);
