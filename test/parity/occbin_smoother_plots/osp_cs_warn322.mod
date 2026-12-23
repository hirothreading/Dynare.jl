// OccBin smoother plots fixture model (see README.md): Dynare 7.2's NKM.mod (../occbin_nkm/NKM_common.inc).
// calib_smoother at the parameters of draw 241 of ../occbin_nkm/smoother_branch_scan.csv (path warning_322_realtime_fallback_cond_ran):
// warning_flag 322: the realtime results are the fallback.
@#include "NKM_common.inc"
occbin_setup(likelihood_piecewise_kalman_filter);
varphip = 101.67308174914021;
phipi = 1.527724904548569;
phiy = 1.1376973132567638;
h = 0.79289369402455923;
rhos = 0.8183299482180848;
rhoi = 0.78498170302386849;
sigz = 0.0029730721772081481;
sigs = 0.012943881119642739;
sigi = 0.0034117341638528792;
stoch_simul(order=1, irf=0, noprint, nograph);
calib_smoother(datafile='nkm_data.csv', first_obs=1, nobs=120) c inom inomnot pi y yg;
