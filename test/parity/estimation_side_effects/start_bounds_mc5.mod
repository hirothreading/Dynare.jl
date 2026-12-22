// A start outside the bounds of estimated_params (crpi = 0.9 < 1). See README.md.
@#include "sw2007_common.inc"
estimated_params_init;
crpi, 0.9;
end;
estimation(datafile='usmodel_data.csv', mode_compute=5, first_obs=1, mh_replic=0, plot_priors=0, nograph, nodiagnostic);
