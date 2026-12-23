// random walk and a cointegrated variable (README.md)
@#include "ur_small.inc"
rho_x = 1;
stoch_simul(order=1, irf=0, nograph, ar=3, contemporaneous_correlation, conditional_variance_decomposition=[1 5]);
