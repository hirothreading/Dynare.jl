// Conditional forecast fixture model (see README.md).
@#include "fs2000_common.inc"
estimation(datafile='fs2000_data.csv', nobs=192, mh_replic=0, plot_priors=0, nograph, mode_compute=0, mode_file=fs2000_rho005_mode, smoother, consider_all_endogenous);
stoch_simul(order=1, irf=0, nograph);
conditional_forecast_paths;
var gy_obs;
periods 1:3;
values 0.01;
end;

set_dynare_seed(5);
conditional_forecast(parameter_set=calibration, controlled_varexo=(e_a), periods=10, replic=100, conf_sig=0.8);
