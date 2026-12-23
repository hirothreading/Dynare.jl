// a root at 1 - 2e-6: stationary for lyapunov_symm (README.md)
@#include "ur_small.inc"
rho_x = 1 - 2e-6;
stoch_simul(order=1, irf=0, nograph, ar=3, contemporaneous_correlation, conditional_variance_decomposition=[1 5]);
