// NKM with the OccBin piecewise Kalman filter from an indeterminate start (phipi = 0.5). See README.md.
@#include "NKM_common.inc"
estimated_params_init;
phipi, 0.5;
end;
occbin_setup(likelihood_piecewise_kalman_filter);
estimation(datafile='nkm_data.csv', nobs=120, first_obs=1, mode_compute=5, mh_replic=0, plot_priors=0, nograph);
