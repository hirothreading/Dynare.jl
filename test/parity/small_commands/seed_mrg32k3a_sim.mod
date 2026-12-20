// small_commands fixture model (see README.md).
@#include "small2_common.inc"
set_dynare_seed('mrg32k3a', 7);
stoch_simul(order=1, periods=12, drop=0, irf=0, nograph);
