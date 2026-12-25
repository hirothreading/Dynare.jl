// parity/sw2007_coverage commands fixture model (README.md): Smets and Wouters (2007).
@#include "sw2007_common.inc"

stoch_simul(order=1, irf=0, nograph);
conditional_forecast_paths;
var robs;
periods 1:4;
values 1.5;
end;

set_dynare_seed(5);
conditional_forecast(parameter_set=calibration, controlled_varexo=(em), periods=12, replic=50, conf_sig=0.5);
plot_conditional_forecast(periods=8) robs y pinfobs;
