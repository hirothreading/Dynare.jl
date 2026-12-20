// calib_smoother fixture model (see README.md).
@#include "fs2000_common.inc"
stoch_simul(order=1, irf=0, nograph);
calib_smoother(datafile='fs2000_data.csv', filtered_vars, filter_step_ahead=[1:2], filter_decomposition, filter_covariance) m P c e W R k d n l gy_obs gp_obs y dA;
