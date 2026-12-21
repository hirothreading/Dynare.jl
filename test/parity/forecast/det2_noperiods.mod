// varexo_det: forecast without the periods option (horizon 5; MATLAB's path then starts with
// maximum_lag + maximum_lead rows at the steady state and grows with zeros up to the last shock).
@#include "det2_common.inc"
stoch_simul(order=1, irf=0, nograph);
forecast(nograph);
