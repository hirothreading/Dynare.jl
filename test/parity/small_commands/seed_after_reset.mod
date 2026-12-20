// small_commands fixture model (see README.md).
@#include "small2_common.inc"
set_dynare_seed(5);
stoch_simul(order=1, periods=20, drop=0, irf=0, nograph);
set_dynare_seed('reset');
