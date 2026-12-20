// small_commands fixture model (see README.md).
@#include "small2_common.inc"
histval;
x(0) = -1;
end;
stoch_simul(order=1, irf=0, nograph);
forecast(periods=6, nograph);
