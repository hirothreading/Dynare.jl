// varexo_det: forecast over a horizon shorter than the deterministic path, a variable list and conf_sig.
@#include "det2_common.inc"
stoch_simul(order=1, irf=0, nograph);
forecast(periods=2, conf_sig=0.8, nograph) y w;
