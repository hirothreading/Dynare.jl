// stoch_simul with periods: the simulation without the initial value; no shocks (zero variance), so
// that the path from histval is the same in MATLAB and in Dynare.jl; graph_format and nodisplay of
// stoch_simul persist to rplot
@#include "rbc.inc"

histval;
k(0) = 25;
a(0) = 0.05;
end;

shocks;
var e; stderr 0;
var u; stderr 0;
end;

stoch_simul(order = 1, periods = 150, irf = 0, nomoments, nofunctions, noprint, nograph, graph_format = pdf);

rplot y k e;
dynatype(ss_all);
dynatype(ss_sel) c e;
dynasave(ss_sel) y e;
dsample 100 149;
options_.rplottype = 2;
rplot y c u;
