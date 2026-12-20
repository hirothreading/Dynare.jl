// small_commands fixture model (see README.md).
@#include "sw2007_common.inc"
estimated_params_bounds;
crhoa, 0.5, 0.99;
stderr ea, 0.05, 1;
czcap, 0.01, 0.5;
end;
estimated_params_remove;
crhob;
stderr eg;
end;
estimation(datafile='usmodel_data.csv', first_obs=1, mh_replic=0, plot_priors=0, nograph, nodiagnostic, mode_compute=0, consider_all_endogenous);
