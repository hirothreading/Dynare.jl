// Smets and Wouters (2007), `model(linear)` (../sw2007/common.inc, copied as sw2007_ss.inc): order 2, then a forecast. See ../README.md.
@#include "sw2007_ss.inc"

stoch_simul(order=2, periods=0, irf=0, nograph, nomoments);
forecast(periods=5);
