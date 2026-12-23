// a root at 1 - 7.5e-7: a unit root for lyapunov_symm (modulus above 2 - qz_criterium = 1 - 1e-6) (README.md)
@#include "ur_small.inc"
rho_x = 1 - 7.5e-7;
stoch_simul(order=1, irf=0, nograph, ar=3, contemporaneous_correlation, conditional_variance_decomposition=[1 5]);
