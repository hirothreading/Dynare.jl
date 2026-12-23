// OccBin smoother plots fixture model (see README.md): Dynare 7.2's NKM.mod (../occbin_nkm/NKM_common.inc).
// The mode file NKM_mh_mode_saved.mat is ../occbin_nkm/full_7.2/'s. A short MCMC: only the files are compared.
@#include "NKM_common.inc"
occbin_setup(likelihood_piecewise_kalman_filter);
estimation(datafile='nkm_data.csv', mode_file=NKM_mh_mode_saved, mode_compute=0, nobs=120, first_obs=1, mh_replic=40, mh_nblocks=1, mh_jscale=0.3, nodiagnostic, plot_priors=0, nograph, smoother, consider_all_endogenous);
