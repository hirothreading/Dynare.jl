// A purely backward linear model at order 2: the zero-Hessian fallback applies first. See ../README.md.
@#include "linear_backward.inc"

stoch_simul(order=2, periods=0, irf=0, nograph, nomoments);
