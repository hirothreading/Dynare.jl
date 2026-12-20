// small_commands fixture model (see README.md).
@#include "small2_common.inc"
histval;
x(-1) = 2*rho1;
x(0) = -rho2;
end;
stoch_simul(order=1, irf=0, nograph);
forecast(periods=6, nograph);
