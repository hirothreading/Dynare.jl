// A start where the model is indeterminate (crpi = 0.9 < 1, the bound of estimated_params lowered to 0.5 by estimated_params_bounds). See README.md.
@#include "sw2007_common.inc"
estimated_params_bounds;
crpi, 0.5, 3;
end;
estimated_params_init;
crpi, 0.9;
end;
estimation(datafile='usmodel_data.csv', mode_compute=5, first_obs=1, mh_replic=0, plot_priors=0, nograph, nodiagnostic);
