// small_commands fixture model (see README.md).
@#include "small2_common.inc"
histval;
x(0) = -1;
x(-1) = 0.2;
end;
set_dynare_seed(3);
stoch_simul(order=1, periods=6, drop=0, irf=0, nograph);
