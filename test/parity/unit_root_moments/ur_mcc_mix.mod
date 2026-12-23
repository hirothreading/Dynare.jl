// McCandless (2008) ch. 9 with both shocks: a subset of variables in another order (README.md)
@#include "ur_mcc_model.inc"
shocks;
var eps_lambda; stderr 0.01;
var eps_g; stderr 0.01;
end;
stoch_simul(order=1, irf=0, nograph, ar=2, contemporaneous_correlation, conditional_variance_decomposition=[1 4]) y m c g p;
