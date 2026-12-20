// calib_smoother fixture model (see README.md).
@#include "fs2000_common.inc"
stoch_simul(order=1, irf=0, nograph);
filter_initial_state;
k(0) = 7;
m(0) = 1.05;
end;

calib_smoother(datafile='fs2000_data.csv') m P c e W R k d n l gy_obs gp_obs y dA;
