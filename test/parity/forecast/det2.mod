// varexo_det: forecast over a horizon longer than the deterministic path (see det2_common.inc).
@#include "det2_common.inc"
stoch_simul(order=1, irf=0, nograph);
forecast(periods=8, nograph);
