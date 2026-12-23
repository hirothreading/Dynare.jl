// qz_criterium = 1.001: a root at 0.9995 is a unit root (above 2 - 1.001 = 0.999) (README.md)
@#include "ur_small.inc"
rho_x = 0.9995;
stoch_simul(order=1, irf=0, nograph, ar=3, contemporaneous_correlation, conditional_variance_decomposition=[1 5], qz_criterium=1.001);
