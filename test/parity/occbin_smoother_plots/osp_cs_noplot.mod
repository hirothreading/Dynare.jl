// OccBin smoother plots fixture model (see README.md): Dynare 7.2's NKM.mod (../occbin_nkm/NKM_common.inc).
// MATLAB's switch of the OccBin smoother's plots (options_.occbin.smoother.plot, default true).
@#include "NKM_common.inc"
occbin_setup(likelihood_piecewise_kalman_filter);
options_.occbin.smoother.plot = false;
stoch_simul(order=1, irf=0, noprint, nograph);
calib_smoother(datafile='nkm_data.csv', first_obs=1, nobs=120) c inom inomnot pi y yg;
