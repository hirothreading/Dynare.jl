// rho = 1 + 7.5e-7: see README.md
@#include "qz_model.inc"
rho = 1 + 7.5e-7;
model(linear);
y = rho*y(-1) + e;
c = 0.5*c(+1) + y;
end;
shocks;
var e; stderr 1;
end;
stoch_simul(order=1, irf=0, nomoments, nocorr, nofunctions);
