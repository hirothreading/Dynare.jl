// parity/sw2007_coverage commands fixture model (README.md): Smets and Wouters (2007).
@#include "sw2007_common.inc"

stoch_simul(order=1, irf=0, nograph);
calib_smoother(datafile='usmodel_data.csv', filtered_vars, filter_step_ahead=[1:2], filter_decomposition, filter_covariance) dy dc dinve labobs pinfobs dw robs y c inve pinf w r lab;
