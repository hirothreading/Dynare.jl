// parity/sw2007_coverage commands fixture model (README.md): Smets and Wouters (2007).
@#include "sw2007_common.inc"

histval;
y(0) = 1.5;
c(0) = 1.2;
inve(0) = -2;
kp(0) = 0.8;
r(0) = 0.4;
pinf(0) = 0.3;
w(0) = -0.6;
a(0) = 0.5;
g(0) = -0.7;
end;

stoch_simul(order=1, irf=0, nograph);
conditional_forecast_paths;
var robs;
periods 1:4;
values 1.5;
end;

set_dynare_seed(5);
conditional_forecast(parameter_set=calibration, controlled_varexo=(em), periods=12, replic=50, conf_sig=0.8);
