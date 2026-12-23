// o2_det1 with a variable list in another order than the declaration (pydynare DYNARE_BUGS.md #368:
// MATLAB's order-2 Mean of the i-th listed variable is the i-th declared variable).
@#include "o2_common.inc"
stoch_simul(order=2, irf=0, nograph);
set_dynare_seed(11);
forecast(periods=6, nograph) k c y;
