// The zero-Hessian fallback at order 3, then a forecast. See ../README.md.
@#include "common.inc"

stoch_simul(order=3, periods=0, irf=0, nograph, nomoments);
forecast(periods=5);
