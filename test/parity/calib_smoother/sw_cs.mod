// calib_smoother fixture model (see README.md).
@#include "sw2007_common.inc"
stoch_simul(order=1, irf=0, nograph);
calib_smoother(datafile='usmodel_data.csv', first_obs=1, nobs=100, filtered_vars, filter_step_ahead=[1:2]) dy dc dinve labobs pinfobs dw robs y c inve pinf w r lab;
