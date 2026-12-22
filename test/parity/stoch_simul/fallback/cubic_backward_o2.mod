// A purely backward model at order 2 whose Hessian is not structurally zero. See ../README.md.
@#include "cubic_backward.inc"

stoch_simul(order=2, periods=0, irf=0, nograph, nomoments);
