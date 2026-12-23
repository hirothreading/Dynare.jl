// McCandless (2008) ch. 9 with both shocks: order 2 without pruning (README.md)
@#include "ur_mcc_model.inc"
shocks;
var eps_lambda; stderr 0.01;
var eps_g; stderr 0.01;
end;
stoch_simul(order=2, irf=0, nograph, ar=2, contemporaneous_correlation, conditional_variance_decomposition=[1 4]);
