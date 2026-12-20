// small_commands fixture model (see README.md).
@#include "fs2000_common.inc"
estimated_params_remove;
del;
stderr e_m;
end;
estimation(datafile='fs2000_data.csv', nobs=192, mh_replic=0, plot_priors=0, nograph, mode_compute=0, consider_all_endogenous);
