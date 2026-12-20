// calib_smoother fixture model (see README.md).
@#include "NKM_common.inc"
occbin_setup(likelihood_piecewise_kalman_filter);
stoch_simul(order=1, irf=0, nograph);
calib_smoother(datafile='nkm_data.csv', first_obs=1, nobs=120, filtered_vars, filter_step_ahead=[1:2]) c inom inomnot pi y yg;
