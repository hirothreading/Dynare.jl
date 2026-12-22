// conditional_forecast at the prior mean between the estimation and stoch_simul. See README.md.
@#include "sw2007_common.inc"
estimation(datafile='usmodel_data.csv', mode_file=usmodel_mode, mode_compute=0, first_obs=1, mh_replic=0, plot_priors=0, nograph, nodiagnostic, smoother, consider_all_endogenous);
conditional_forecast_paths;
var robs;
periods 1:4;
values 1.5;
end;
conditional_forecast(parameter_set=prior_mean, controlled_varexo=(em), periods=12, replic=50);
stoch_simul(order=1, irf=10, periods=0, nograph, nomoments, nofunctions);
