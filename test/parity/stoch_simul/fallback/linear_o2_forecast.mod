// The zero-Hessian fallback, then a forecast (PYDYNARE_TRIAGE.md #960). See ../README.md.
@#include "common.inc"

stoch_simul(order=2, periods=0, irf=0, nograph, nomoments);
forecast(periods=5);
