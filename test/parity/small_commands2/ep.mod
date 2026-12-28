// rplot, dynatype and dynasave after extended_path
@#include "rbc.inc"

shocks;
var e; periods 2; values 0.02;
var u; periods 4; values 0.05;
end;

extended_path(periods = 8, order = 0);

rplot y k e;
dynatype(ep_all);
dynatype(ep_sel) y e;
dynasave(ep_sel) k u;

// a stoch_simul without periods keeps oo_.endo_simul and makes oo_.exo_simul the steady state
shocks;
var u; stderr 0.001;
end;
stoch_simul(order = 1, irf = 0, nomoments, nofunctions, noprint);
dynatype(ep_after_ss) y e;
