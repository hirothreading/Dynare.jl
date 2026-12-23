// OccBin smoother plots fixture model (see README.md): Dynare 7.2's NKM.mod (../occbin_nkm/NKM_common.inc).
@#include "NKM_common.inc"
occbin_setup(likelihood_piecewise_kalman_filter);
stoch_simul(order=1, irf=0, noprint, nograph, nodisplay, graph_format=pdf);
calib_smoother(datafile='nkm_data.csv', first_obs=1, nobs=120) c inom inomnot pi y yg;
