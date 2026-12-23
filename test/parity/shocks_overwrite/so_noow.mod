// Two shocks blocks without overwrite: the second one changes some entries, the others stay (control case).
@#include "so_model.inc"
shocks;
var e; stderr 0.02;
var u; stderr 0.03;
var v; stderr 0.01;
var e, u = 0.0001;
var c; stderr 0.03;
end;
stoch_simul(order=1, irf=0, nograph, conditional_variance_decomposition=[1 4]);
