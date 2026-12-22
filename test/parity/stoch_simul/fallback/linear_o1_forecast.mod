// The same forecast at order 1 (it works): the contrast to linear_o2_forecast.mod.
@#include "common.inc"

stoch_simul(order=1, periods=0, irf=0, nograph, nomoments);
forecast(periods=5);
