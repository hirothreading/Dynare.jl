// A start where the log prior density is -Inf (czcap = 1, the upper bound of its beta prior: info 40). See README.md.
@#include "sw2007_common.inc"
estimated_params_init;
czcap, 1.0;
end;
estimation(datafile='usmodel_data.csv', mode_compute=5, first_obs=1, mh_replic=0, plot_priors=0, nograph, nodiagnostic);
