// Posterior graphs fixture model (see README.md): the forecast command on Smets and Wouters (2007), 13 variables (two figures).
@#include "sw2007_common.inc"
stoch_simul(order=1, irf=0, noprint);
forecast(periods=6) dy robs pinfobs y c pinf r yf w lab kp inve zcap;
