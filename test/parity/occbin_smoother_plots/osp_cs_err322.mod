// OccBin smoother plots fixture model (see README.md): Dynare 7.2's NKM.mod (../occbin_nkm/NKM_common.inc).
// calib_smoother at the parameters of draw 13 of ../occbin_nkm/smoother_branch_scan.csv (path error_flag_322_realtime_failed):
// error_flag 322: the realtime pass fails and the iterations do not converge (no results stored, no figure).
@#include "NKM_common.inc"
occbin_setup(likelihood_piecewise_kalman_filter);
varphip = 94.930913351641721;
phipi = 1.5616198921424971;
phiy = 0.44640269547147693;
h = 0.72533612055778685;
rhos = 0.97309429978288187;
rhoi = 0.75627249212973324;
sigz = 0.0082047322740854776;
sigs = 0.020902491799038088;
sigi = 0.0079902405083417411;
stoch_simul(order=1, irf=0, noprint, nograph);
calib_smoother(datafile='nkm_data.csv', first_obs=1, nobs=120) c inom inomnot pi y yg;
