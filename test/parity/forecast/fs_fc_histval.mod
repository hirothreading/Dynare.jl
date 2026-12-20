// Forecast fixture model (see README.md).
@#include "fs2000_common.inc"
histval;
k(0) = 7;
m(0) = 1.05;
end;

stoch_simul(order=1, irf=0, nograph);
forecast(periods=12, nograph);
