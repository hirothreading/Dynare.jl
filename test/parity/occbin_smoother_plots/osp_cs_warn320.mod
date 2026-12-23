// OccBin smoother plots fixture model (see README.md): Dynare 7.2's NKM.mod (../occbin_nkm/NKM_common.inc).
// calib_smoother at the parameters of draw 63 of ../occbin_nkm/smoother_branch_scan.csv (path warning_320_other_regime_realtime_failed_cond_ran):
// warning_flag 320: converged to other regimes than the realtime ones.
@#include "NKM_common.inc"
occbin_setup(likelihood_piecewise_kalman_filter);
varphip = 62.995397785594761;
phipi = 2.0967586016754476;
phiy = 0.65215811613801189;
h = 0.66199677182143246;
rhos = 0.88854249268696295;
rhoi = 0.7952298743879983;
sigz = 0.0020629589568465158;
sigs = 0.004964586395993266;
sigi = 0.0039434277224026856;
stoch_simul(order=1, irf=0, noprint, nograph);
calib_smoother(datafile='nkm_data.csv', first_obs=1, nobs=120) c inom inomnot pi y yg;
