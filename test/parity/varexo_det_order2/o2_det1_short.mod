// o2_det1 with a horizon (2) shorter than the deterministic path (exo_det_length = 4) and conf_sig.
@#include "o2_common.inc"
stoch_simul(order=2, irf=0, nograph);
set_dynare_seed(11);
forecast(periods=2, conf_sig=0.8, nograph);
