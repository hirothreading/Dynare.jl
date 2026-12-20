// small_commands fixture model (see README.md).
@#include "fs2000_common.inc"
estimated_params_bounds;
alp, 0.2, 0.5;
bet, 0.98, 0.999;
stderr e_a, 0.01, 0.1;
end;
estimation(datafile='fs2000_data.csv', nobs=192, mh_replic=0, plot_priors=0, nograph, mode_compute=0, consider_all_endogenous);
