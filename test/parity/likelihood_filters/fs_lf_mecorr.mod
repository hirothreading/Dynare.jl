// likelihood_filters fixture model (README.md): fs2000 with correlated measurement errors.
@#include "fs2000_common.inc"

shocks;
var gp_obs; stderr 0.003;
var gy_obs; stderr 0.002;
corr gp_obs, gy_obs = 0.4;
end;

estimation(datafile='fs2000_data.csv', nobs=192, mode_compute=0, mode_file=fs2000_rho005_mode, mh_replic=0, plot_priors=0, nograph, nodiagnostic);
