// OccBin smoother plots fixture model (see README.md): Dynare 7.2's NKM.mod (../occbin_nkm/NKM_common.inc).
@#include "NKM_common.inc"
occbin_setup(likelihood_piecewise_kalman_filter);
estimation(datafile='nkm_data.csv', mode_compute=0, nobs=120, first_obs=1, mh_replic=0, smoother, consider_all_endogenous);
