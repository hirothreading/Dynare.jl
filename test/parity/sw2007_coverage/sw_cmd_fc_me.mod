// parity/sw2007_coverage commands fixture model (README.md): Smets and Wouters (2007).
@#include "sw2007_common.inc"

shocks;
var dy; stderr 0.1;
var pinfobs; stderr 0.05;
end;

histval;
y(0) = 1.5;
c(0) = 1.2;
inve(0) = -2;
kp(0) = 0.8;
r(0) = 0.4;
pinf(0) = 0.3;
w(0) = -0.6;
a(0) = 0.5;
g(0) = -0.7;
end;

stoch_simul(order=1, irf=0, noprint);
forecast(periods=8, conf_sig=0.8) y c dy pinfobs robs;
