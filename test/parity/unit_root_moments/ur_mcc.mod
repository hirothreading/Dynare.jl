// McCandless (2008) ch. 9 with both shocks: order 1, every moment (README.md)
@#include "ur_mcc_model.inc"
shocks;
var eps_lambda; stderr 0.01;
var eps_g; stderr 0.01;
end;
stoch_simul(order=1, irf=0, nograph, ar=3, contemporaneous_correlation, conditional_variance_decomposition=[1 4 10]);
