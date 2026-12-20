// calib_smoother fixture model (see README.md).
@#include "fs2000_common.inc"
stoch_simul(order=1, irf=0, nograph);
calib_smoother(datafile='fs2000_data.csv', first_obs=21, nobs=100) m P c e W R k d n l gy_obs gp_obs y dA;
