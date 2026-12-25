// parity/sw2007_coverage commands fixture model (README.md): Smets and Wouters (2007).
@#include "sw2007_common.inc"

stoch_simul(order=1, irf=0, nograph);
filter_initial_state;
kp(0) = 3;
kpf(0) = 2;
a(0) = 0.5;
b(0) = -0.4;
g(0) = 1;
r(0) = 0.6;
c(0) = -1;
end;

calib_smoother(datafile='usmodel_data.csv', filtered_vars) dy dc dinve labobs pinfobs dw robs y c inve pinf w r lab;
