// The usual use of overwrite: a second block that sets one shock only; the other shocks, the correlation,
// the measurement errors and the deterministic shock of block 1 are gone (zero variances).
@#include "so_model.inc"
shocks(overwrite);
var e; stderr 0.02;
end;
stoch_simul(order=1, irf=0, nograph, conditional_variance_decomposition=[1 4]);
