// McCandless (2008) ch. 9 with both shocks: order 1, band-pass filter (README.md)
@#include "ur_mcc_model.inc"
shocks;
var eps_lambda; stderr 0.01;
var eps_g; stderr 0.01;
end;
stoch_simul(order=1, irf=0, nograph, ar=2, bandpass_filter=[6 32], contemporaneous_correlation);
