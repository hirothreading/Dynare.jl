// Shock decomposition graphs fixture model (see README.md): Dynare 7.2's NKM.mod (../occbin_nkm/NKM_common.inc), with OccBin.
// initial_condition_decomposition has no parameter_set option: after an estimation at the mode of NKM_mh_mode_saved.mat
// (../occbin_nkm/full_7.2/).
@#include "NKM_common.inc"
occbin_setup(likelihood_piecewise_kalman_filter);
estimation(datafile='nkm_data.csv', mode_file=NKM_mh_mode_saved, mode_compute=0, nobs=120, first_obs=1, mh_replic=0, plot_priors=0, nograph, smoother, consider_all_endogenous);
initial_condition_decomposition(nodisplay) y pi;
