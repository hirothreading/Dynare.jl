// rho = 1.0007, stoch_simul(qz_criterium=1.001): see README.md
@#include "qz_model.inc"
rho = 1.0007;
model(linear);
y = rho*y(-1) + e;
c = 0.5*c(+1) + y;
end;
shocks;
var e; stderr 1;
end;
stoch_simul(order=1, irf=0, nomoments, nocorr, nofunctions, qz_criterium=1.001);
