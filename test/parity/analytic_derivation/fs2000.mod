// The estimations of tests/analytic_derivatives/fs2000_analytic_derivation.mod, fs2000_analytic_derivation_diag_H.mod (DIAG_H) and
// fs2000_analytic_derivation_newrat.mod of Dynare 7.2's test suite (SOURCE.md): their estimated_params block with priors. Other macro variables:
// NO_ME: no measurement errors; DEEP: also the other parameters of the model; NO_CORR_ME: the correlation of the measurement errors calibrated;
// NO_CORR_SHOCKS: that of the shocks not estimated; COMMAND: the options of an estimation command, DATA: its file
@#include "fs2000_common.inc"
estimated_params;
alp, 0.33, beta_pdf, 0.356, 0.02;
@#ifdef DEEP
bet, 0.99, beta_pdf, 0.993, 0.002;
gam, 0.003, normal_pdf, 0.0085, 0.003;
mst, 1.011, normal_pdf, 1.0002, 0.007;
rho, 0.7, beta_pdf, 0.129, 0.223;
psi, 0.787, gamma_pdf, 0.65, 0.05;
del, 0.02, weibull_pdf, 0.02, 0.005;
@#endif
stderr e_a, @{STDERR_A}, inv_gamma_pdf, 0.035449, inf;
stderr e_m, @{STDERR_M}, inv_gamma2_pdf, 0.02, inf;
@#ifndef NO_CORR_SHOCKS
corr e_a, e_m, 0.1, uniform_pdf, , ,-1, 1;
@#endif
@#ifndef NO_ME
stderr gy_obs, 0.005, inv_gamma_pdf, 0.005, inf;
stderr gp_obs, 0.005, inv_gamma_pdf, 0.005, inf;
@#ifndef DIAG_H
@#ifndef NO_CORR_ME
corr gp_obs, gy_obs, 0.05, uniform_pdf, , ,-1, 1;
@#endif
@#endif
@#endif
end;
@#ifdef COMMAND
@#ifndef DATA
@#define DATA = "fs2000_data.csv"
@#endif
estimation(order=1, datafile='@{DATA}', mh_replic=0, plot_priors=0, nograph, @{COMMAND});
@#endif
