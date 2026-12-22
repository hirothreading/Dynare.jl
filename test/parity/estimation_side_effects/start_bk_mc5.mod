// A start where the model has no stable solution (calfa = 1: Blanchard-Kahn, info 3). See README.md.
@#include "sw2007_common.inc"
estimated_params_init;
calfa, 1.0;
end;
estimation(datafile='usmodel_data.csv', mode_compute=5, first_obs=1, mh_replic=0, plot_priors=0, nograph, nodiagnostic);
