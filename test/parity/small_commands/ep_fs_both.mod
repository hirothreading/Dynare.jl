// small_commands fixture model (see README.md).
@#include "fs2000_common.inc"
estimated_params_bounds;
alp, 0.2, 0.5;
del, 0.001, 0.05;
end;
estimated_params_remove;
del;
rho;
end;
estimation(datafile='fs2000_data.csv', nobs=192, mh_replic=0, plot_priors=0, nograph, mode_compute=0, consider_all_endogenous);
