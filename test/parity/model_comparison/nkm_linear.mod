// Dynare 7.2's tests/occbin/filter/NKM_common.inc without the zero lower bound: the linear model of the comparison of
// nkm_occbin.mod. NKM_linear.inc: ../occbin_nkm/NKM_common.inc less its occbin_constraints block and the equation of the bound (cut by
// run_matlab.sh and the test). The mode file is that of a search of MATLAB with mode_compute=4 (make_fixtures.m).
@#include "NKM_linear.inc"
estimation(datafile='nkm_data.csv', nobs=120, first_obs=1, mode_file=nkm_linear_mode, mode_compute=0, mh_replic=0, plot_priors=0, nograph);
