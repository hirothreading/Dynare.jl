// varexo_det at order 2: one deterministic exogenous variable, shocks in periods 1, 2 and 4
// (exo_det_length = 4), forecast over a longer horizon (6). Seed for the simulated bands.
@#include "o2_common.inc"
stoch_simul(order=2, irf=0, nograph);
set_dynare_seed(11);
forecast(periods=6, nograph);
