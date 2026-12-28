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

// the initial conditions' decomposition that init2shocks needs is computed with the sample and the parameters of
// shock_decomposition; with realtime, init2shocks is ignored
shock_decomposition(parameter_set=prior_mean, first_obs=5, nobs=60, nograph) y c;
plot_shock_decomposition(init2shocks) y;
realtime_shock_decomposition(parameter_set=prior_mean, nobs=30, presample=28, nograph) y;
plot_shock_decomposition(init2shocks, realtime=1) y;
