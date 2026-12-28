// init2shocks fixture model (see README.md): Smets and Wouters (2007), ../sw2007/sw2007_common.inc.
@#include "sw2007_common.inc"
estimation(datafile='usmodel_data.csv', mode_file=usmodel_mode, mode_compute=0, mh_replic=0, plot_priors=0, nograph, nodiagnostic, smoother, consider_all_endogenous);

init2shocks;
a, ea;
b eb;
g eg;
qs eqs;
ms em;
spinf epinf;
sw ew;
end;

init2shocks(name = capital);
kp eqs;
k eqs;
c eb;
end;

shock_groups(name=sw_groups);
'technology and supply' = ea, eqs;
'demand' = eb, eg;
'monetary policy' = em;
end;

// the command initial_condition_decomposition after a shock_decomposition with options of its own
shock_decomposition(parameter_set=prior_mean, first_obs=5, nobs=60, nograph) y c;
initial_condition_decomposition(nodisplay) y;
plot_shock_decomposition(init2shocks) y;
