// Shock decomposition fixture model (see README.md); the model and the data are in the included files.
@#include "sw2007_common.inc"
estimation(datafile='usmodel_data.csv', mode_file=usmodel_mode, mode_compute=0, first_obs=1, mh_replic=0, plot_priors=0, nograph, nodiagnostic, smoother, consider_all_endogenous);
shock_groups(name=sw_groups);
'technology and supply' = ea, eqs;
'demand' = eb, eg;
'monetary policy' = em;
end;

shock_groups;
'demand shocks' = eb, eg;
end;

shock_decomposition(parameter_set=posterior_mode, nobs=60, use_shock_groups=sw_groups, nograph) y c;
