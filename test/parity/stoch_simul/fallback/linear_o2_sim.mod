// The zero-Hessian fallback with a simulation and IRFs inside stoch_simul (they run at order 1). See ../README.md.
@#include "common.inc"

stoch_simul(order=2, periods=200, drop=50, irf=8, nograph, nomoments);
