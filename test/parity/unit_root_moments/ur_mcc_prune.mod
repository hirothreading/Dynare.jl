// McCandless (2008) ch. 9 with both shocks: order 2 with pruning (MATLAB: an error) (README.md)
@#include "ur_mcc_model.inc"
shocks;
var eps_lambda; stderr 0.01;
var eps_g; stderr 0.01;
end;
stoch_simul(order=2, pruning, irf=0, nograph, ar=2);
