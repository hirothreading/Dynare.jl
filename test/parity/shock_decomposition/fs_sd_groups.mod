// Shock decomposition fixture model (see README.md); the model and the data are in the included files.
@#include "fs2000_common.inc"
estimation(datafile='fs2000_data.csv', nobs=192, mh_replic=0, plot_priors=0, nograph, mode_compute=0, mode_file=fs2000_rho005_mode, smoother, consider_all_endogenous);
shock_groups(name=fs_groups);
'technology' = e_a;
end;

shock_groups;
'money' = e_m;
'technology' = e_a;
end;

shock_decomposition(parameter_set=posterior_mode, use_shock_groups=fs_groups, nograph) y;
