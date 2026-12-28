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

// the variables of the first figure with init2shocks, which computes the decomposition of the initial conditions, and the
// squeeze without a list
shock_decomposition(nograph) y c;
plot_shock_decomposition(init2shocks) y c;
squeeze_shock_decomposition;
