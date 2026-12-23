// o2_det1 with pruning: stoch_simul computes the order-2 varexo_det terms and the pruned moments;
// forecast stops (forecasts.run: "forecasting with varexo_det does not support pruning").
@#include "o2_common.inc"
stoch_simul(order=2, pruning, irf=0, nograph);
forecast(periods=6, nograph);
