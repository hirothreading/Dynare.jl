// Conditional forecast fixture model (see README.md).
@#include "sw2007_common.inc"
estimation(datafile='usmodel_data.csv', mode_file=usmodel_mode, mode_compute=0, first_obs=1, mh_replic=0, plot_priors=0, nograph, nodiagnostic, smoother, consider_all_endogenous);
conditional_forecast_paths;
var robs;
periods 1:4;
values 1.5;
var pinfobs;
periods 1:2;
values 1.0;
end;

set_dynare_seed(5);
conditional_forecast(parameter_set=posterior_mode, controlled_varexo=(em, epinf), periods=12, replic=50, conf_sig=0.8);
