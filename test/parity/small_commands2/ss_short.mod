// periods <= drop: MATLAB simulates nothing (dynatype stops); Dynare.jl keeps its simulation
@#include "rbc.inc"
shocks;
var e; stderr 0.01;
end;
stoch_simul(order = 1, periods = 30, irf = 0, nomoments, nofunctions, noprint);
dynatype(short) y;
