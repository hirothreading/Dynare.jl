// Fixture model of the data command (see README.md): Smets and Wouters (2007), ../sw2007/sw2007_common.inc.
@#include "sw2007_common.inc"
data(file='usmodel_dated.csv', first_obs=1965Q1, last_obs=2004Q4);
estimation(mode_file=usmodel_mode, mode_compute=0, mh_replic=0, plot_priors=0, nograph, nodiagnostic, smoother, consider_all_endogenous);
shock_decomposition(nograph) y c;
conditional_forecast_paths;
var robs;
periods 1:4;
values 1.5;
end;

set_dynare_seed(5);
conditional_forecast(parameter_set=posterior_mode, controlled_varexo=(em), periods=12, replic=50, conf_sig=0.8);
