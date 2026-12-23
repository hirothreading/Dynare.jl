// Shock decomposition graphs fixture model (see README.md): Dynare 7.2's NKM.mod (../occbin_nkm/NKM_common.inc), with OccBin.
@#include "NKM_common.inc"
occbin_setup(likelihood_piecewise_kalman_filter);
stoch_simul(order=1, irf=0, noprint);
realtime_shock_decomposition(parameter_set=calibration, datafile='nkm_data.csv', first_obs=1, nobs=120, presample=117, nograph) y pi;
